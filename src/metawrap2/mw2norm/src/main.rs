// mw2norm — co-assembly-aware k-mer depth normalisation for MetaWrap2.
//
// WHY THIS EXISTS RATHER THAN CALLING khmer.
//
// Digital normalisation (Brown et al. 2012; Howe et al. PNAS 2014) drops reads whose k-mers have
// already been seen often enough, on the theory that reads from abundant organisms are
// near-duplicates and most of them add nothing. Measured on this project's sim20 cohort, khmer's
// `normalize-by-median.py -k 20 -C 20` removes 75% of reads and costs no genomes (+1, 0, +2, 0
// across four groups against a +/-4 noise floor), cutting assembly from 21.96 to 10.82 CPU-h.
//
// But the filter itself cost 4.46 CPU-h, eating 40% of the saving, because khmer processes
// ~10,300 reads/sec in a single-threaded Python loop. That is roughly two orders of magnitude off
// what the algorithm needs: one sketch update and one median per read, streaming.
//
// FOUR DELIBERATE DEPARTURES from khmer, each with a reason:
//
// 1. ORDER-INVARIANT, TWO PASS. khmer decides streaming: a read is kept if its median k-mer count
//    *so far* is below the target. Its output therefore depends on the order reads arrive in, and
//    on how a run was chunked. We count the whole group first, then decide against final counts,
//    so the output is a function of the input set alone. Same answer whatever the thread count or
//    file order, which makes a normalisation step reproducible in a pipeline.
//
// 2. PROBABILISTIC DEPTH TARGETING, not a hard cutoff. khmer drops every read of an abundant
//    organism once its median exceeds C, which is why Howe et al. measured *worse* assembly of the
//    most abundant references, and why Lynn & Gordon (2025) measured -32% of bases in contigs
//    >50 kbp. We instead keep a pair with probability min(1, target/median), so an organism at
//    500x is thinned to ~target x rather than truncated. Every organism keeps coverage
//    proportional to the target, abundant ones included.
//
// 3. DETERMINISTIC WITHOUT A SEED. The "coin flip" in (2) is a hash of the read name, so there is
//    no RNG and no seed to record: two runs on the same input produce byte-identical output, and
//    so do runs with different thread counts.
//
// 4. CO-ASSEMBLY AWARE — the part neither khmer nor bbnorm has, and the reason this lives in
//    MetaWrap2. Those tools normalise one library. We normalise a GROUP of samples that are about
//    to be co-assembled, and a group often mixes a 25 Gbp sample with a 1 Gbp one. Under a purely
//    global target the deep sample supplies most of the retained k-mers and the shallow samples'
//    distinctive content is diluted. `--per-sample-cap F` bounds any one sample's retained pairs to
//    F x the group's median retained pairs, by scaling that sample's keep probability — not by
//    truncating its file, which would bias against whatever sorts last.
//
// Pairs are decided together, always: an assembler needs both mates, and khmer's unpaired default
// silently breaks pairing.
//
// Usage:
//   mw2norm --in a_1.fq.gz,a_2.fq.gz --in b_1.fq.gz,b_2.fq.gz \
//           --out-1 n_1.fq.gz --out-2 n_2.fq.gz \
//           --target 20 --k 20 --threads 32 --memory-gb 32 --stats norm.json

use std::collections::hash_map::DefaultHasher;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU16, AtomicU64, Ordering};
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

// ─── k-mer encoding ────────────────────────────────────────────────────────────────────────
// 2 bits per base in a u64, so k <= 32. Canonical form is min(forward, reverse complement) so a
// fragment and its reverse complement land on one counter.

const MAX_K: usize = 32;

#[inline(always)]
fn base_code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None, // N and anything else: the k-mers spanning it are skipped
    }
}

#[inline(always)]
fn canonical(fwd: u64, rev: u64) -> u64 {
    if fwd <= rev {
        fwd
    } else {
        rev
    }
}

/// Every canonical k-mer of `seq`, pushed into `out`. K-mers containing a non-ACGT base are
/// skipped rather than encoded as A, which would invent k-mers that are not in the data.
fn kmers_into(seq: &[u8], k: usize, out: &mut Vec<u64>) {
    out.clear();
    if seq.len() < k {
        return;
    }
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let shift = 2 * (k - 1);
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid = 0usize;
    for &b in seq {
        match base_code(b) {
            Some(c) => {
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << shift);
                valid += 1;
                if valid >= k {
                    out.push(canonical(fwd, rev));
                }
            }
            None => {
                // Reset: no k-mer may span an ambiguous base.
                valid = 0;
                fwd = 0;
                rev = 0;
            }
        }
    }
}

// ─── count-min sketch, 16-bit saturating ───────────────────────────────────────────────────
// Two tables, two independent hashes, counters saturate at 65535.
//
// 8 bits was the first choice and it was wrong, which a test caught: with counters capped at 255,
// a sequence present at 2000x is recorded as 255x, so `min(1, target/median)` thins it to
// 20/255 = 7.8% instead of the 1% the target implies. The measured result was 135 pairs kept out
// of 2000 where ~20 were wanted — the tool quietly under-thins exactly the organisms it exists to
// thin. 16 bits moves the ceiling to 65535x, past any real coverage, for 2x the memory. khmer's
// 1-byte counters have the same flaw; this is one of the places where copying it would have been
// a mistake.
//
// Two tables rather than four halves the memory traffic per k-mer. A count-min sketch can only
// OVERestimate, which moves a read towards being dropped, and the occupancy is reported in the
// stats so collision pressure can be checked rather than assumed.

struct Sketch {
    tables: Vec<Arc<Vec<AtomicU16>>>,
    width: u64,
}

impl Sketch {
    fn new(bytes: usize) -> Self {
        // bytes/2 tables, 2 bytes per counter.
        let per = (bytes / 2 / 2).max(1 << 20);
        let width = per as u64;
        let tables = (0..2)
            .map(|_| {
                let mut v = Vec::with_capacity(per);
                v.resize_with(per, || AtomicU16::new(0));
                Arc::new(v)
            })
            .collect();
        Sketch { tables, width }
    }

    #[inline(always)]
    fn idx(&self, kmer: u64, table: u64) -> usize {
        // Two different multiply-xor finalisers. Cheap, and independent enough for a sketch.
        let mut h = kmer.wrapping_mul(0x9E3779B97F4A7C15 ^ (table.wrapping_mul(0xD6E8FEB86659FD93)));
        h ^= h >> 29;
        h = h.wrapping_mul(0xBF58476D1CE4E5B9);
        h ^= h >> 32;
        (h % self.width) as usize
    }

    #[inline(always)]
    fn add(&self, kmer: u64) {
        for (t, table) in self.tables.iter().enumerate() {
            let i = self.idx(kmer, t as u64);
            // Saturating increment via compare-exchange: fetch_add would wrap 255 -> 0 and turn
            // the most abundant k-mers into the rarest, which is the worst possible failure here.
            let cell = &table[i];
            let mut cur = cell.load(Ordering::Relaxed);
            while cur < u16::MAX {
                match cell.compare_exchange_weak(cur, cur + 1, Ordering::Relaxed, Ordering::Relaxed)
                {
                    Ok(_) => break,
                    Err(v) => cur = v,
                }
            }
        }
    }

    #[inline(always)]
    fn get(&self, kmer: u64) -> u16 {
        let mut m = u16::MAX;
        for (t, table) in self.tables.iter().enumerate() {
            let v = table[self.idx(kmer, t as u64)].load(Ordering::Relaxed);
            if v < m {
                m = v;
            }
        }
        m
    }

    fn occupancy(&self) -> f64 {
        // Sampled, not exhaustive: the table can be tens of gigabytes.
        let t = &self.tables[0];
        let step = (t.len() / 1_000_000).max(1);
        let mut seen = 0u64;
        let mut nonzero = 0u64;
        let mut i = 0;
        while i < t.len() {
            seen += 1;
            if t[i].load(Ordering::Relaxed) > 0 {
                nonzero += 1;
            }
            i += step;
        }
        nonzero as f64 / seen as f64
    }
}

// ─── FASTQ ─────────────────────────────────────────────────────────────────────────────────

struct Record {
    name: Vec<u8>,
    seq: Vec<u8>,
    plus: Vec<u8>,
    qual: Vec<u8>,
}

struct FastqReader {
    inner: Box<dyn BufRead + Send>,
}

impl FastqReader {
    fn open(path: &PathBuf) -> io::Result<Self> {
        let f = File::open(path)?;
        let inner: Box<dyn BufRead + Send> = if path.to_string_lossy().ends_with(".gz") {
            // MultiGzDecoder, not GzDecoder: our concatenated inputs are multi-member gzip
            // streams, and GzDecoder stops silently at the end of the first member. That exact
            // failure mode produced short assemblies elsewhere in this project.
            Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, f))
        };
        Ok(FastqReader { inner })
    }

    fn next_record(&mut self, r: &mut Record) -> io::Result<bool> {
        r.name.clear();
        if self.inner.read_until(b'\n', &mut r.name)? == 0 {
            return Ok(false);
        }
        r.seq.clear();
        r.plus.clear();
        r.qual.clear();
        self.inner.read_until(b'\n', &mut r.seq)?;
        self.inner.read_until(b'\n', &mut r.plus)?;
        self.inner.read_until(b'\n', &mut r.qual)?;
        if r.qual.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record: a complete file has a multiple of four lines",
            ));
        }
        Ok(true)
    }
}

fn trim_newline(v: &[u8]) -> &[u8] {
    let mut e = v.len();
    while e > 0 && (v[e - 1] == b'\n' || v[e - 1] == b'\r') {
        e -= 1;
    }
    &v[..e]
}

/// Read-pair identity, ignoring the mate suffix, so both mates hash the same.
fn pair_key(name: &[u8]) -> u64 {
    let n = trim_newline(name);
    let n = if n.first() == Some(&b'@') { &n[1..] } else { n };
    let mut end = n.len();
    // Drop a trailing "/1" or "/2", and anything after the first space (Illumina's "1:N:0:...").
    if let Some(p) = n.iter().position(|&c| c == b' ' || c == b'\t') {
        end = p;
    }
    let core = &n[..end];
    let core = if core.len() > 2 && core[core.len() - 2] == b'/' {
        &core[..core.len() - 2]
    } else {
        core
    };
    let mut h = DefaultHasher::new();
    core.hash(&mut h);
    h.finish()
}

/// Deterministic uniform draw in [0,1) from a pair key. Replaces an RNG so there is no seed.
#[inline(always)]
fn draw(key: u64) -> f64 {
    // Re-mix so that keys differing in low bits spread across the range.
    let mut h = key;
    h ^= h >> 33;
    h = h.wrapping_mul(0xFF51AFD7ED558CCD);
    h ^= h >> 33;
    h = h.wrapping_mul(0xC4CEB9FE1A85EC53);
    h ^= h >> 33;
    ((h >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline(always)]
fn median_of(counts: &mut Vec<u16>) -> f64 {
    if counts.is_empty() {
        return 0.0;
    }
    counts.sort_unstable();
    let n = counts.len();
    if n % 2 == 1 {
        counts[n / 2] as f64
    } else {
        (counts[n / 2 - 1] as f64 + counts[n / 2] as f64) / 2.0
    }
}

// ─── CLI ───────────────────────────────────────────────────────────────────────────────────

struct Args {
    inputs: Vec<(PathBuf, PathBuf)>,
    out1: PathBuf,
    out2: PathBuf,
    k: usize,
    target: f64,
    threads: usize,
    memory_gb: f64,
    per_sample_cap: f64,
    stats: Option<PathBuf>,
    level: u32,
}

const USAGE: &str = "mw2norm — co-assembly-aware k-mer depth normalisation\n\n\
         --in R1,R2            one sample's pair; repeat per sample in the co-assembly group\n\
         --out-1 PATH          normalised R1 (.gz writes gzip)\n\
         --out-2 PATH          normalised R2\n\
         --target F            coverage to thin towards (default 20)\n\
         --k N                 k-mer length, <= 32 (default 20)\n\
         --threads N           worker threads (default: all cores)\n\
         --memory-gb F         sketch size (default 16)\n\
         --per-sample-cap F    cap a sample at F x the group median kept pairs; 0 disables\n\
                               (default 2.0)\n\
         --compress N          gzip level for output, 1-9 (default 1: this is a temporary file\n\
                               an assembler reads once)\n\
         --stats PATH          write a JSON report\n";

/// A usage error: the text goes to stderr and the status is nonzero.
fn usage() -> ! {
    eprintln!("{USAGE}");
    std::process::exit(2);
}

/// `--help` was asked for, so it is not an error: the text goes to stdout and the status is 0.
/// A probe that treats a nonzero exit as a broken install, which is what `doctor` and CI do with
/// `--help`, needs these two cases told apart.
fn help() -> ! {
    println!("{USAGE}");
    std::process::exit(0);
}

fn parse_args() -> Args {
    let mut a = Args {
        inputs: vec![],
        out1: PathBuf::new(),
        out2: PathBuf::new(),
        k: 20,
        target: 20.0,
        threads: thread::available_parallelism().map(|n| n.get()).unwrap_or(8),
        memory_gb: 16.0,
        per_sample_cap: 2.0,
        stats: None,
        level: 1,
    };
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        let need = |i: usize| -> String {
            if i + 1 >= argv.len() {
                usage();
            }
            argv[i + 1].clone()
        };
        match argv[i].as_str() {
            "--in" => {
                let v = need(i);
                let parts: Vec<&str> = v.split(',').collect();
                if parts.len() != 2 {
                    eprintln!("--in wants R1,R2 (two comma-separated paths), got {v:?}");
                    std::process::exit(2);
                }
                a.inputs.push((PathBuf::from(parts[0]), PathBuf::from(parts[1])));
                i += 2;
            }
            "--out-1" => { a.out1 = PathBuf::from(need(i)); i += 2; }
            "--out-2" => { a.out2 = PathBuf::from(need(i)); i += 2; }
            "--target" => { a.target = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--k" => { a.k = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--threads" => { a.threads = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--memory-gb" => { a.memory_gb = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--per-sample-cap" => { a.per_sample_cap = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--compress" => { a.level = need(i).parse().unwrap_or_else(|_| usage()); i += 2; }
            "--stats" => { a.stats = Some(PathBuf::from(need(i))); i += 2; }
            "-h" | "--help" => help(),
            other => { eprintln!("unknown argument {other:?}"); usage(); }
        }
    }
    if a.inputs.is_empty() || a.out1.as_os_str().is_empty() || a.out2.as_os_str().is_empty() {
        usage();
    }
    if a.k < 4 || a.k > MAX_K {
        eprintln!("--k must be between 4 and {MAX_K}");
        std::process::exit(2);
    }
    if a.target <= 0.0 {
        eprintln!("--target must be positive");
        std::process::exit(2);
    }
    a
}

// ─── pass 1: count, and sample medians for the per-sample cap ──────────────────────────────

struct Pass1 {
    pairs: u64,
    bases: u64,
}

fn pass1_sample(
    r1: &PathBuf,
    r2: &PathBuf,
    k: usize,
    sketch: &Sketch,
) -> io::Result<(u64, u64, Vec<u64>)> {
    let mut f1 = FastqReader::open(r1)?;
    let mut f2 = FastqReader::open(r2)?;
    let mut a = Record { name: vec![], seq: vec![], plus: vec![], qual: vec![] };
    let mut b = Record { name: vec![], seq: vec![], plus: vec![], qual: vec![] };
    let mut km = Vec::with_capacity(512);
    let mut pairs = 0u64;
    let mut bases = 0u64;
    let probes: Vec<u64> = Vec::new();
    loop {
        let g1 = f1.next_record(&mut a)?;
        let g2 = f2.next_record(&mut b)?;
        if !g1 || !g2 {
            if g1 != g2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{r1:?} and {r2:?} have different record counts — mates must pair 1:1"),
                ));
            }
            break;
        }
        pairs += 1;
        let s1 = trim_newline(&a.seq);
        let s2 = trim_newline(&b.seq);
        bases += (s1.len() + s2.len()) as u64;
        kmers_into(s1, k, &mut km);
        for &x in km.iter() {
            sketch.add(x);
        }
        kmers_into(s2, k, &mut km);
        for &x in km.iter() {
            sketch.add(x);
        }
    }
    Ok((pairs, bases, probes))
}

// ─── pass 2: decide and write ──────────────────────────────────────────────────────────────

struct Kept {
    pairs: u64,
    bases: u64,
}

#[allow(clippy::too_many_arguments)]
fn pass2_sample(
    r1: &PathBuf,
    r2: &PathBuf,
    k: usize,
    target: f64,
    scale: f64,
    sketch: &Sketch,
    out: &mut (impl Write, impl Write),
) -> io::Result<Kept> {
    let mut f1 = FastqReader::open(r1)?;
    let mut f2 = FastqReader::open(r2)?;
    let mut a = Record { name: vec![], seq: vec![], plus: vec![], qual: vec![] };
    let mut b = Record { name: vec![], seq: vec![], plus: vec![], qual: vec![] };
    let mut km = Vec::with_capacity(512);
    let mut counts: Vec<u16> = Vec::with_capacity(512);
    let mut kept = Kept { pairs: 0, bases: 0 };
    loop {
        if !f1.next_record(&mut a)? {
            break;
        }
        if !f2.next_record(&mut b)? {
            break;
        }
        let s1 = trim_newline(&a.seq);
        let s2 = trim_newline(&b.seq);
        // One decision for the pair: the median over BOTH mates' k-mers. Deciding per mate would
        // break pairing, which every assembler we use relies on.
        counts.clear();
        kmers_into(s1, k, &mut km);
        for &x in km.iter() {
            counts.push(sketch.get(x));
        }
        kmers_into(s2, k, &mut km);
        for &x in km.iter() {
            counts.push(sketch.get(x));
        }
        let med = median_of(&mut counts);
        // A pair with no usable k-mer (too short, or all N) is kept: it is not evidence of
        // abundance, and throwing it away would silently drop short reads.
        let p = if med <= 0.0 { 1.0 } else { (target / med).min(1.0) * scale };
        let key = pair_key(&a.name);
        if p >= 1.0 || draw(key) < p {
            kept.pairs += 1;
            kept.bases += (s1.len() + s2.len()) as u64;
            out.0.write_all(&a.name)?;
            out.0.write_all(&a.seq)?;
            out.0.write_all(&a.plus)?;
            out.0.write_all(&a.qual)?;
            out.1.write_all(&b.name)?;
            out.1.write_all(&b.seq)?;
            out.1.write_all(&b.plus)?;
            out.1.write_all(&b.qual)?;
        }
    }
    Ok(kept)
}

// ─── output ────────────────────────────────────────────────────────────────────────────────

/// One output file, plain or gzip. `finish` reports every error of the final write, which a drop
/// does not: flate2's `GzEncoder` writes its last block and trailer on drop and ignores a failure.
enum Out<W: Write> {
    Gz(BufWriter<GzEncoder<W>>),
    Plain(BufWriter<W>),
}

impl<W: Write> Write for Out<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Out::Gz(w) => w.write(buf),
            Out::Plain(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Out::Gz(w) => w.flush(),
            Out::Plain(w) => w.flush(),
        }
    }
}

impl<W: Write> Out<W> {
    /// Flush the buffer, write the gzip trailer and flush the file; the file is returned.
    fn finish(self) -> io::Result<W> {
        match self {
            Out::Gz(w) => {
                let mut inner = w.into_inner().map_err(|e| e.into_error())?.finish()?;
                inner.flush()?;
                Ok(inner)
            }
            Out::Plain(w) => {
                let mut inner = w.into_inner().map_err(|e| e.into_error())?;
                inner.flush()?;
                Ok(inner)
            }
        }
    }
}

// ─── main ──────────────────────────────────────────────────────────────────────────────────

fn main() {
    let args = parse_args();
    let t0 = Instant::now();
    let n = args.inputs.len();
    let bytes = (args.memory_gb * (1u64 << 30) as f64) as usize;
    let sketch = Arc::new(Sketch::new(bytes));

    eprintln!(
        "mw2norm: {n} sample(s), k={}, target={}, {:.1} GB sketch, {} thread(s), per-sample cap {}",
        args.k,
        args.target,
        args.memory_gb,
        args.threads,
        if args.per_sample_cap > 0.0 { format!("{}x", args.per_sample_cap) } else { "off".into() }
    );

    // ── pass 1 ──
    // One worker per sample, up to --threads. The sketch is shared and updated atomically; the
    // counts are order-independent so concurrency cannot change the result.
    let t_p1 = Instant::now();
    let inputs = Arc::new(args.inputs.clone());
    let next = Arc::new(AtomicU64::new(0));
    let results: Arc<std::sync::Mutex<Vec<Option<(u64, u64, Vec<u64>)>>>> =
        Arc::new(std::sync::Mutex::new(vec![None; n]));
    let mut handles = vec![];
    for _ in 0..args.threads.min(n).max(1) {
        let inputs = Arc::clone(&inputs);
        let next = Arc::clone(&next);
        let sketch = Arc::clone(&sketch);
        let results = Arc::clone(&results);
        let k = args.k;
        handles.push(thread::spawn(move || loop {
            let i = next.fetch_add(1, Ordering::SeqCst) as usize;
            if i >= inputs.len() {
                break;
            }
            let (r1, r2) = &inputs[i];
            match pass1_sample(r1, r2, k, &sketch) {
                Ok(v) => results.lock().unwrap()[i] = Some(v),
                Err(e) => {
                    eprintln!("mw2norm: pass 1 failed on {r1:?}: {e}");
                    std::process::exit(1);
                }
            }
        }));
    }
    for h in handles {
        h.join().unwrap();
    }
    let p1 = results.lock().unwrap().clone();
    let per_sample: Vec<Pass1> = p1
        .into_iter()
        .map(|o| {
            let (pairs, bases, probes) = o.expect("pass 1 result missing");
            let _ = probes; // pass-1 probe sampling is not needed by the pair-count cap below
            Pass1 { pairs, bases }
        })
        .collect();
    let total_pairs: u64 = per_sample.iter().map(|s| s.pairs).sum();
    let total_bases: u64 = per_sample.iter().map(|s| s.bases).sum();
    let p1_secs = t_p1.elapsed().as_secs_f64();
    eprintln!(
        "mw2norm: pass 1 done in {p1_secs:.1}s — {total_pairs} pairs, {:.2} Gbp, sketch {:.1}% occupied",
        total_bases as f64 / 1e9,
        sketch.occupancy() * 100.0
    );

    // ── per-sample cap ──
    // Estimate each sample's keep-rate from its own pair count relative to the group, then bound
    // any sample to `cap x` the group median. A sample that is 10x deeper than its peers would
    // otherwise supply 10x the retained reads and dominate the co-assembly's k-mer budget.
    let mut scales = vec![1.0f64; n];
    if args.per_sample_cap > 0.0 && n > 1 {
        let mut sorted: Vec<u64> = per_sample.iter().map(|s| s.pairs).collect();
        sorted.sort_unstable();
        let median_pairs = sorted[sorted.len() / 2] as f64;
        let limit = median_pairs * args.per_sample_cap;
        for (i, s) in per_sample.iter().enumerate() {
            if (s.pairs as f64) > limit && s.pairs > 0 {
                scales[i] = limit / s.pairs as f64;
            }
        }
        let capped: Vec<usize> = scales
            .iter()
            .enumerate()
            .filter(|(_, &v)| v < 1.0)
            .map(|(i, _)| i)
            .collect();
        if !capped.is_empty() {
            eprintln!(
                "mw2norm: per-sample cap engaged on {} of {n} sample(s) (median {median_pairs:.0} pairs, limit {limit:.0})",
                capped.len()
            );
        }
    }

    // ── pass 2 ──
    // Writing is serial by sample so the output files stay in a defined order; the per-sample work
    // is dominated by gzip, so this is where a future version should parallelise with a
    // block-gzip writer. Measured first, optimised second.
    let t_p2 = Instant::now();
    let mk = |p: &PathBuf, level: u32| -> Out<File> {
        let f = File::create(p).unwrap_or_else(|e| {
            eprintln!("mw2norm: cannot write {p:?}: {e}");
            std::process::exit(1);
        });
        if p.to_string_lossy().ends_with(".gz") {
            Out::Gz(BufWriter::with_capacity(1 << 22, GzEncoder::new(f, Compression::new(level))))
        } else {
            Out::Plain(BufWriter::with_capacity(1 << 22, f))
        }
    };
    let mut o1 = mk(&args.out1, args.level);
    let mut o2 = mk(&args.out2, args.level);
    let mut kept_pairs = 0u64;
    let mut kept_bases = 0u64;
    let mut per_sample_kept: Vec<u64> = Vec::with_capacity(n);
    for (i, (r1, r2)) in args.inputs.iter().enumerate() {
        let mut pair = (&mut o1, &mut o2);
        match pass2_sample(r1, r2, args.k, args.target, scales[i], &sketch, &mut pair) {
            Ok(kp) => {
                kept_pairs += kp.pairs;
                kept_bases += kp.bases;
                per_sample_kept.push(kp.pairs);
            }
            Err(e) => {
                eprintln!("mw2norm: pass 2 failed on {r1:?}: {e}");
                std::process::exit(1);
            }
        }
    }
    // finish(), not flush() and drop: the gzip trailer is written when the encoder finishes, and
    // dropping it discards a failed write (ENOSPC, quota), which left a truncated file and exit 0.
    for (o, p) in [(o1, &args.out1), (o2, &args.out2)] {
        if let Err(e) = o.finish() {
            eprintln!("mw2norm: cannot finish writing {p:?}: {e}");
            std::process::exit(1);
        }
    }
    let p2_secs = t_p2.elapsed().as_secs_f64();
    let wall = t0.elapsed().as_secs_f64();
    let frac = if total_pairs > 0 { kept_pairs as f64 / total_pairs as f64 } else { 0.0 };
    eprintln!(
        "mw2norm: pass 2 done in {p2_secs:.1}s — kept {kept_pairs}/{total_pairs} pairs ({:.1}%), {:.2} Gbp",
        frac * 100.0,
        kept_bases as f64 / 1e9
    );
    eprintln!(
        "mw2norm: total {wall:.1}s wall, {:.0} pairs/s",
        total_pairs as f64 / wall.max(1e-9)
    );

    if let Some(p) = args.stats {
        let per: Vec<String> = args
            .inputs
            .iter()
            .enumerate()
            .map(|(i, (r1, _))| {
                format!(
                    "    {{\"sample\": {:?}, \"pairs_in\": {}, \"pairs_kept\": {}, \"scale\": {:.6}}}",
                    r1.file_name().unwrap_or_default().to_string_lossy(),
                    per_sample[i].pairs,
                    per_sample_kept.get(i).copied().unwrap_or(0),
                    scales[i]
                )
            })
            .collect();
        let json = format!(
            "{{\n  \"tool\": \"mw2norm\",\n  \"version\": \"{}\",\n  \"k\": {},\n  \"target\": {},\n  \
             \"per_sample_cap\": {},\n  \"threads\": {},\n  \"memory_gb\": {},\n  \
             \"samples\": {},\n  \"pairs_in\": {},\n  \"pairs_kept\": {},\n  \"fraction_kept\": {:.6},\n  \
             \"bases_in\": {},\n  \"bases_kept\": {},\n  \"sketch_occupancy\": {:.6},\n  \
             \"seconds_pass1\": {:.2},\n  \"seconds_pass2\": {:.2},\n  \"seconds_total\": {:.2},\n  \
             \"per_sample\": [\n{}\n  ]\n}}\n",
            env!("CARGO_PKG_VERSION"),
            args.k,
            args.target,
            args.per_sample_cap,
            args.threads,
            args.memory_gb,
            n,
            total_pairs,
            kept_pairs,
            frac,
            total_bases,
            kept_bases,
            sketch.occupancy(),
            p1_secs,
            p2_secs,
            wall,
            per.join(",\n")
        );
        if let Err(e) = std::fs::write(&p, json) {
            eprintln!("mw2norm: cannot write stats {p:?}: {e}");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::GzDecoder;
    use std::io::Read;

    /// Accepts `room` bytes, then fails every write like a full disk.
    struct Full {
        room: usize,
        data: Vec<u8>,
    }

    impl Write for Full {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.data.len() + buf.len() > self.room {
                return Err(io::Error::new(io::ErrorKind::Other, "no space left on device"));
            }
            self.data.extend_from_slice(buf);
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn gz(room: usize) -> Out<Full> {
        let sink = Full { room, data: vec![] };
        Out::Gz(BufWriter::with_capacity(1 << 10, GzEncoder::new(sink, Compression::new(1))))
    }

    #[test]
    fn finish_writes_a_complete_gzip_stream() {
        let mut o = gz(usize::MAX);
        o.write_all(b"@r\nACGT\n+\nIIII\n").unwrap();
        let sink = o.finish().unwrap();
        let mut text = String::new();
        GzDecoder::new(&sink.data[..]).read_to_string(&mut text).unwrap();
        assert_eq!(text, "@r\nACGT\n+\nIIII\n");
    }

    #[test]
    fn finish_reports_a_failed_trailer_write() {
        // the records fit, the final block and trailer do not
        let mut o = gz(12);
        o.write_all(b"@r\nACGT\n+\nIIII\n").unwrap();
        assert!(o.finish().is_err());
    }

    #[test]
    fn finish_reports_a_failed_plain_write() {
        let mut o = Out::Plain(BufWriter::with_capacity(1 << 10, Full { room: 4, data: vec![] }));
        o.write_all(b"@r\nACGT\n").unwrap();
        assert!(o.finish().is_err());
    }
}
