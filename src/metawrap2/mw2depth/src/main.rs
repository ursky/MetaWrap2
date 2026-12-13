//! Fold `samtools depth` rows into two running sums per contig.
//!
//! The depth stage is O(assembly bases x BAMs): `samtools depth` writes one row per reference
//! position per BAM, which is about 20 billion rows for a 1.1 Gbp catalogue and 18 samples. The
//! producer is not what makes that slow. Measured on a 20 Mbp, 19 million row fixture,
//! `samtools view -u -e <identity> | samtools depth` writes those rows in 0.97 s (19.5M rows/s)
//! while the pandas reader that used to consume them took 4.87 s (3.9M rows/s), so four fifths of
//! the stage was the consumer and the writer spent the run blocked on the pipe.
//!
//! This program replaces that consumer. It reads the rows, keeps `sum(depth)` and `sum(depth^2)`
//! per contig over the same trimmed window `metawrap2.depth` uses, and writes the two sums per
//! contig as little-endian f64 on stdout. The caller folds them straight into its matrix, so no
//! floating-point value is ever formatted or re-parsed on the way.
//!
//! What it does not do is decide anything about coverage. Which records count is `samtools view`'s
//! identity expression and `samtools depth`'s own flag and mapping-quality filters, upstream in the
//! pipe, so there is still one definition of coverage and it is htslib's. This program only adds up
//! what arrives.
//!
//! Two things make it fast enough that `samtools depth` is the wall:
//!
//! * Every byte of the stream is read exactly once. Fields are parsed where they are found instead
//!   of being searched for twice (once for the line end, once for the tabs).
//! * The contig name is looked up once per contig, not once per row. `samtools depth` emits rows
//!   grouped by reference, so comparing a row's name with the previous row's turns 20 billion hash
//!   lookups into one per contig.

use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::process::ExitCode;

/// First eight bytes of the output, so a caller reading a truncated or foreign stream says so
/// rather than folding whatever bytes it got into a depth table.
const MAGIC: &[u8; 8] = b"MW2DEPTH";

/// Read buffer. Large enough that the per-read overhead disappears against the parse.
const READ_BUF: usize = 1 << 20;

const USAGE: &str = "\
usage: mw2depth --contigs <file> --edge-bases <n>

Reads `samtools depth` rows on stdin and writes two little-endian f64 per contig on stdout:
sum(depth) and sum(depth^2) over the trimmed window, in the order the contigs file lists them.

  --contigs <file>     tab-separated name and length, one contig per line, in output order
  --edge-bases <n>     bases trimmed from each contig end before summing (0 trims nothing)
";

/// One contig's trim window, as the half-open bounds the caller's filter uses: a position counts
/// when `low < pos <= high`.
struct Window {
    low: u64,
    high: u64,
}

/// The running sums, and which contig the rows are currently in.
struct Folder {
    index: HashMap<Vec<u8>, usize>,
    windows: Vec<Window>,
    sum: Vec<f64>,
    sum_sq: Vec<f64>,
    /// The previous row's contig name, and the row it folds into. `None` for a name the contigs
    /// file does not list: a BAM can carry references the table does not measure (a contig below
    /// `--min-contig-len`, or a BAM aligned against something else), and those rows are dropped,
    /// as the pandas reader dropped them for having no index entry.
    current_name: Vec<u8>,
    current: Option<usize>,
}

impl Folder {
    fn new(contigs: &[(Vec<u8>, u64)], edge_bases: u64) -> Result<Folder, String> {
        let mut index = HashMap::with_capacity(contigs.len());
        let mut windows = Vec::with_capacity(contigs.len());
        for (row, (name, length)) in contigs.iter().enumerate() {
            if index.insert(name.clone(), row).is_some() {
                return Err(format!(
                    "the contigs file lists {} twice, so a row could be folded into either.",
                    String::from_utf8_lossy(name)
                ));
            }
            // A contig of <= 2 * edge_bases is measured whole, so it is not lost to the binner.
            // The same rule as metawrap2.depth.trimmed_widths, which computes the divisor.
            let trimmable = *length > 2 * edge_bases;
            windows.push(Window {
                low: if trimmable { edge_bases } else { 0 },
                high: if trimmable { length - edge_bases } else { *length },
            });
        }
        Ok(Folder {
            index,
            windows,
            sum: vec![0.0; contigs.len()],
            sum_sq: vec![0.0; contigs.len()],
            current_name: Vec::new(),
            current: None,
        })
    }

    fn add(&mut self, name: &[u8], pos: u64, depth: f64) {
        if name != &self.current_name[..] {
            self.current_name.clear();
            self.current_name.extend_from_slice(name);
            self.current = self.index.get(name).copied();
        }
        if let Some(row) = self.current {
            let window = &self.windows[row];
            if pos > window.low && pos <= window.high {
                self.sum[row] += depth;
                self.sum_sq[row] += depth * depth;
            }
        }
    }

    /// Fold every complete row in `buf`, returning how many bytes were used.
    ///
    /// A trailing partial row is left for the next read, which is why the count is returned rather
    /// than the whole buffer being assumed consumed.
    fn fold(&mut self, buf: &[u8]) -> Result<usize, String> {
        let end = buf.len();
        let mut at = 0usize;
        while at < end {
            let row_start = at;
            while at < end && buf[at] != b'\t' {
                at += 1;
            }
            if at == end {
                return Ok(row_start);
            }
            let name_end = at;
            at += 1;

            let digits_start = at;
            let mut pos: u64 = 0;
            while at < end && buf[at].is_ascii_digit() {
                pos = pos * 10 + (buf[at] - b'0') as u64;
                at += 1;
            }
            if at == end {
                return Ok(row_start);
            }
            if at == digits_start || buf[at] != b'\t' {
                return Err(bad_row(&buf[row_start..], "its second field is not a position"));
            }
            at += 1;

            let depth_start = at;
            let mut whole: u64 = 0;
            while at < end && buf[at].is_ascii_digit() {
                whole = whole * 10 + (buf[at] - b'0') as u64;
                at += 1;
            }
            if at == end {
                return Ok(row_start);
            }
            let depth = if buf[at] == b'\n' {
                if at == depth_start {
                    return Err(bad_row(&buf[row_start..], "its third field is not a depth"));
                }
                whole as f64
            } else {
                // samtools writes an integer depth, and the digit loop above is the whole of the
                // hot path. Anything else is still parsed, as the pandas reader's float column
                // parsed it, rather than refused.
                while at < end && buf[at] != b'\n' {
                    at += 1;
                }
                if at == end {
                    return Ok(row_start);
                }
                parse_float(&buf[depth_start..at])
                    .ok_or_else(|| bad_row(&buf[row_start..], "its third field is not a depth"))?
            };
            at += 1;
            self.add(&buf[row_start..name_end], pos, depth);
        }
        Ok(at)
    }

    fn write(&self, out: &mut impl Write) -> io::Result<()> {
        let mut blob = Vec::with_capacity(16 + 16 * self.sum.len());
        blob.extend_from_slice(MAGIC);
        blob.extend_from_slice(&(self.sum.len() as u64).to_le_bytes());
        for row in 0..self.sum.len() {
            blob.extend_from_slice(&self.sum[row].to_le_bytes());
            blob.extend_from_slice(&self.sum_sq[row].to_le_bytes());
        }
        out.write_all(&blob)?;
        out.flush()
    }
}

fn parse_float(field: &[u8]) -> Option<f64> {
    std::str::from_utf8(field).ok()?.trim().parse::<f64>().ok()
}

fn bad_row(rest: &[u8], why: &str) -> String {
    let row = rest.split(|b| *b == b'\n').next().unwrap_or(rest);
    let shown = String::from_utf8_lossy(&row[..row.len().min(120)]).into_owned();
    format!(
        "{} is not a `samtools depth` row: {}. Expected a contig name, a position and a depth, \
         separated by tabs.",
        shown.trim_end(),
        why
    )
}

/// Read `name<TAB>length` per line, keeping the file's order: it is the caller's row order.
fn read_contigs(path: &str) -> Result<Vec<(Vec<u8>, u64)>, String> {
    let text = std::fs::read(path).map_err(|problem| format!("cannot read {path}: {problem}"))?;
    let mut contigs = Vec::new();
    for (number, line) in text.split(|b| *b == b'\n').enumerate() {
        let line = match line.split_last() {
            Some((b'\r', head)) => head,
            _ => line,
        };
        if line.is_empty() {
            continue;
        }
        let mut fields = line.split(|b| *b == b'\t');
        let name = fields.next().unwrap_or_default();
        let length = fields.next().and_then(parse_u64);
        match (name.is_empty(), length) {
            (false, Some(length)) => contigs.push((name.to_vec(), length)),
            _ => {
                return Err(format!(
                    "{}, line {}: expected a contig name and a length separated by a tab.",
                    path,
                    number + 1
                ))
            }
        }
    }
    // An empty file is allowed, and sums nothing. The caller lists the contigs it is measuring,
    // and a run whose minimum contig length excludes every contig measures none: refusing that
    // would make this path fail where the pandas reader it replaces writes a table with no rows.
    Ok(contigs)
}

fn parse_u64(field: &[u8]) -> Option<u64> {
    if field.is_empty() || !field.iter().all(|b| b.is_ascii_digit()) {
        return None;
    }
    std::str::from_utf8(field).ok()?.parse::<u64>().ok()
}

#[derive(Debug)]
struct Options {
    contigs: String,
    edge_bases: u64,
}

/// Each flag and its value is a separate argument, which is how the caller passes them. A single
/// `--flag value` word is rejected here with the usage, because that is how `mw2norm` was reached
/// for three releases without ever running (see releases/2.1.11.md).
fn parse_args(argv: Vec<String>) -> Result<Options, String> {
    let mut contigs: Option<String> = None;
    let mut edge_bases: Option<u64> = None;
    let mut rest = argv.into_iter();
    while let Some(argument) = rest.next() {
        match argument.as_str() {
            "--contigs" => {
                contigs = Some(rest.next().ok_or("--contigs needs a file.".to_string())?);
            }
            "--edge-bases" => {
                let value = rest.next().ok_or("--edge-bases needs a number.".to_string())?;
                edge_bases = Some(
                    parse_u64(value.as_bytes())
                        .ok_or(format!("--edge-bases {value} is not a whole number."))?,
                );
            }
            "-h" | "--help" => return Err(USAGE.to_string()),
            other => {
                return Err(format!("unknown argument {other}.\n\n{USAGE}"));
            }
        }
    }
    Ok(Options {
        contigs: contigs.ok_or("--contigs is required.".to_string())?,
        edge_bases: edge_bases.ok_or("--edge-bases is required.".to_string())?,
    })
}

fn run(options: Options) -> Result<(), String> {
    let contigs = read_contigs(&options.contigs)?;
    let mut folder = Folder::new(&contigs, options.edge_bases)?;
    let mut input = io::stdin().lock();
    let mut buf = vec![0u8; READ_BUF];
    let mut filled = 0usize;
    loop {
        let read = input
            .read(&mut buf[filled..])
            .map_err(|problem| format!("cannot read the depth rows: {problem}"))?;
        if read == 0 {
            break;
        }
        filled += read;
        let used = folder.fold(&buf[..filled])?;
        buf.copy_within(used..filled, 0);
        filled -= used;
        if filled == buf.len() {
            // A row longer than the whole buffer is not a row. Growing instead would turn a
            // stream of the wrong kind into unbounded memory.
            return Err(format!(
                "a single row is longer than {READ_BUF} bytes, so this is not `samtools depth` \
                 output."
            ));
        }
    }
    if filled > 0 {
        // A last row with no newline. Terminating it keeps the parser's one rule, that a row ends
        // at a newline, instead of giving the end of the stream a second meaning.
        buf.truncate(filled);
        buf.push(b'\n');
        let used = folder.fold(&buf)?;
        if used != buf.len() {
            return Err(bad_row(&buf[used..], "it ends in the middle of a field"));
        }
    }
    folder
        .write(&mut io::stdout().lock())
        .map_err(|problem| format!("cannot write the sums: {problem}"))
}

fn main() -> ExitCode {
    match parse_args(std::env::args().skip(1).collect()).and_then(run) {
        Ok(()) => ExitCode::SUCCESS,
        Err(problem) => {
            eprintln!("mw2depth: {problem}");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sums(contigs: &[(&str, u64)], edge_bases: u64, rows: &str) -> Vec<(f64, f64)> {
        let listed: Vec<(Vec<u8>, u64)> = contigs
            .iter()
            .map(|(name, length)| (name.as_bytes().to_vec(), *length))
            .collect();
        let mut folder = Folder::new(&listed, edge_bases).unwrap();
        let used = folder.fold(rows.as_bytes()).unwrap();
        assert_eq!(used, rows.len(), "every row of the fixture has to be consumed");
        folder
            .sum
            .iter()
            .zip(folder.sum_sq.iter())
            .map(|(sum, sum_sq)| (*sum, *sum_sq))
            .collect()
    }

    #[test]
    fn a_row_outside_the_trimmed_window_is_not_counted() {
        // Length 1000 with 75 trimmed from each end counts 76..=925.
        let rows = "c1\t75\t9\nc1\t76\t2\nc1\t925\t3\nc1\t926\t9\n";
        assert_eq!(sums(&[("c1", 1000)], 75, rows), vec![(5.0, 13.0)]);
    }

    #[test]
    fn a_contig_too_short_to_trim_is_measured_whole() {
        let rows = "c1\t1\t2\nc1\t150\t3\n";
        assert_eq!(sums(&[("c1", 150)], 75, rows), vec![(5.0, 13.0)]);
    }

    #[test]
    fn a_contig_the_contigs_file_does_not_list_is_dropped() {
        let rows = "c1\t1\t2\nmystery\t1\t5\nc1\t2\t3\n";
        assert_eq!(sums(&[("c1", 10)], 0, rows), vec![(5.0, 13.0)]);
    }

    #[test]
    fn a_name_that_repeats_after_another_contig_keeps_accumulating() {
        // The name is cached, so a return to an earlier contig must look it up again.
        let rows = "c1\t1\t2\nc2\t1\t4\nc1\t2\t3\n";
        assert_eq!(sums(&[("c1", 10), ("c2", 10)], 0, rows), vec![(5.0, 13.0), (4.0, 16.0)]);
    }

    #[test]
    fn a_partial_row_is_left_for_the_next_read() {
        let listed = vec![(b"c1".to_vec(), 10u64)];
        let mut folder = Folder::new(&listed, 0).unwrap();
        let first = b"c1\t1\t2\nc1\t2\t3";
        assert_eq!(folder.fold(first).unwrap(), 7);
        assert_eq!(folder.sum[0], 2.0);
        let rest = b"c1\t2\t3\n";
        assert_eq!(folder.fold(rest).unwrap(), rest.len());
        assert_eq!(folder.sum[0], 5.0);
    }

    #[test]
    fn a_fractional_depth_is_parsed_rather_than_refused() {
        assert_eq!(sums(&[("c1", 10)], 0, "c1\t1\t2.5\n"), vec![(2.5, 6.25)]);
    }

    #[test]
    fn a_row_that_is_not_three_fields_names_itself_in_the_error() {
        let listed = vec![(b"c1".to_vec(), 10u64)];
        let mut folder = Folder::new(&listed, 0).unwrap();
        let problem = folder.fold(b"c1\tnot_a_position\t2\n").unwrap_err();
        assert!(problem.contains("not_a_position"), "{problem}");
    }

    #[test]
    fn the_sums_are_written_as_little_endian_pairs_behind_the_magic() {
        let listed = vec![(b"c1".to_vec(), 10u64), (b"c2".to_vec(), 10u64)];
        let mut folder = Folder::new(&listed, 0).unwrap();
        folder.fold(b"c1\t1\t3\n").unwrap();
        let mut out: Vec<u8> = Vec::new();
        folder.write(&mut out).unwrap();
        assert_eq!(&out[..8], MAGIC);
        assert_eq!(u64::from_le_bytes(out[8..16].try_into().unwrap()), 2);
        assert_eq!(f64::from_le_bytes(out[16..24].try_into().unwrap()), 3.0);
        assert_eq!(f64::from_le_bytes(out[24..32].try_into().unwrap()), 9.0);
        assert_eq!(f64::from_le_bytes(out[32..40].try_into().unwrap()), 0.0);
        assert_eq!(out.len(), 16 + 32);
    }

    #[test]
    fn no_contig_to_measure_sums_nothing_rather_than_failing() {
        let mut folder = Folder::new(&[], 75).unwrap();
        assert_eq!(folder.fold(b"c1\t1\t5\n").unwrap(), 7);
        let mut out: Vec<u8> = Vec::new();
        folder.write(&mut out).unwrap();
        assert_eq!(out.len(), 16, "the magic and a count of zero, and no sums");
    }

    #[test]
    fn a_flag_and_its_value_in_one_argument_is_refused() {
        let problem = parse_args(vec!["--contigs c.tsv".to_string()]).unwrap_err();
        assert!(problem.contains("unknown argument"), "{problem}");
    }
}
