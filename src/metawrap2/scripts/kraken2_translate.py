"""Translate KRAKEN2 taxid annotations into full taxonomy-string annotations.

Ported from MetaWrap1's ``kraken2_translate.py``. Uses the NCBI ``names.dmp`` / ``nodes.dmp``
files inside the KRAKEN2 database to walk each taxid up to the root and build a
``;``-joined lineage. Run standalone
(``python -m metawrap2.scripts.kraken2_translate <db> <in.krak2> <out.kraken2>``) or import
:func:`translate_kraken2_annotations` in-process.
"""

from __future__ import annotations

import os
import re
import sys

from ..io.stream import stream_file


class TaxonomyMismatch(Exception):
    """The taxdump does not describe a taxid the Kraken2 output uses."""


#: What to do about a taxid the taxdump does not name. The two files can come from different NCBI
#: releases: a prebuilt Kraken2 index carries its own taxonomy, and the configured TAXDUMP is a
#: separate snapshot, so any taxid added or merged between the two releases is unknown here.
MISMATCH_HINT = (
    "The Kraken2 database and the NCBI taxdump used to name its taxids come from different "
    "releases. Point TAXDUMP in metawrap2.toml at the taxonomy that was built with this Kraken2 "
    "database, or download a matching one with `metawrap2 install-db taxdump`."
)


def get_full_name(taxid, names_map, ranks_map):
    """Generate the full taxonomic lineage string for a taxid.

    Raises :class:`TaxonomyMismatch` for a taxid the names file does not describe, rather than the
    bare ``KeyError`` that named no file, no sample and no cause.
    """
    taxid_lineage = []
    while True:
        taxid_lineage.append(taxid)
        if taxid not in ranks_map:
            break
        new_taxid = ranks_map[taxid]
        if taxid == new_taxid:
            break
        else:
            taxid = new_taxid

    names_lineage = []
    for taxid in taxid_lineage:
        if taxid not in names_map:
            raise TaxonomyMismatch(
                "taxid %s has no scientific name in the taxonomy. %s" % (taxid, MISMATCH_HINT)
            )
        names_lineage.append(names_map[taxid])

    return ";".join(reversed(names_lineage))


def find_taxdump_file(kraken2_db, filename, extra_dirs=()):
    """Locate a taxdump file (names.dmp / nodes.dmp) for a Kraken2 database.

    ``kraken2-build`` puts the taxonomy under ``<db>/taxonomy/``, while the prebuilt
    (genome-idx) databases have ``names.dmp``/``nodes.dmp`` at the top level. Both are searched,
    then any caller-supplied directories such as the configured TAXDUMP.
    """
    candidates = [
        os.path.join(kraken2_db, "taxonomy", filename),
        os.path.join(kraken2_db, filename),
    ]
    candidates += [os.path.join(d, filename) for d in extra_dirs if d]
    for path in candidates:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(
        "Could not find %s for the Kraken2 database %s. Looked in:\n  %s\n"
        "Prebuilt Kraken2 databases keep it at the top level; kraken2-build puts it under "
        "taxonomy/. If yours has neither, set TAXDUMP in metawrap2.toml to an NCBI taxdump "
        "directory (metawrap2 install-db taxdump)."
        % (filename, kraken2_db, "\n  ".join(candidates))
    )


def load_kraken_db_metadata(kraken2_db, taxdump_dirs=()):
    """Load NCBI name and parent-node maps needed to expand taxids into lineage strings."""
    print("Loading NCBI node names")
    names_path = find_taxdump_file(kraken2_db, "names.dmp", taxdump_dirs)
    names_map = {}
    with stream_file(names_path, desc="loading names.dmp") as fh:
        for line in fh:
            cut = line.rstrip().split("\t")
            taxid = cut[0]
            name = cut[2]
            entry_type = cut[6]
            if entry_type == "scientific name":
                names_map[taxid] = name

    print("Loading NCBI taxonomic ranks")
    ranks_path = find_taxdump_file(kraken2_db, "nodes.dmp", taxdump_dirs)
    ranks_map = {}
    with stream_file(ranks_path, desc="loading nodes.dmp") as fh:
        for line in fh:
            cut = line.rstrip().split("\t")
            taxid = cut[0]
            parent_taxid = cut[2]
            ranks_map[taxid] = parent_taxid
    return names_map, ranks_map


def taxid_of(field):
    """The taxid in Kraken2's third column, written either bare or as ``Name (taxid 1234)``.

    Every command template passes ``--use-names``, which gives the parenthesised form. Reading
    only that form dropped the last digit of a bare taxid.
    """
    found = re.search(r"\(\s*taxid\s+(\d+)\s*\)", field)
    if found:
        return found.group(1)
    return field.strip()


def translate_kraken2_annotations(
    annotation_file=None, kraken2_db=None, output=None, taxdump_dirs=()
):
    """Translate the kraken2 annotations in *annotation_file* from taxids to lineage strings."""
    print("Translating kraken2 annotations")
    # Size as well as existence: an interrupted run leaves a zero-byte file, which was accepted
    # as done and gave a kronagram of nothing.
    if os.path.isfile(output) and os.path.getsize(output):
        print("The translated kraken2 output already exists. Skipping...")
        return

    names_map, ranks_map = load_kraken_db_metadata(kraken2_db, taxdump_dirs)
    print("Writing translated taxonomy names to %s" % output)
    desc = "translating %s" % os.path.basename(annotation_file)
    with open(output, "w") as out_handle, stream_file(annotation_file, desc=desc) as handle:
        for number, line in enumerate(handle, start=1):
            cut = line.rstrip().split("\t")
            if len(cut) < 2:
                continue
            contig = cut[1]
            if cut[0] == "U" or len(cut) < 3:
                taxonomy = ""
            else:
                taxid = taxid_of(cut[2])
                try:
                    taxonomy = get_full_name(taxid, names_map, ranks_map)
                except TaxonomyMismatch as problem:
                    raise TaxonomyMismatch(
                        "%s, line %d (%s): %s" % (annotation_file, number, contig, problem)
                    ) from None
            out_handle.write("%s\t%s\n" % (contig, taxonomy))


def main(argv) -> int:
    database_location = argv[0]
    kraken_file = argv[1]
    output_file = argv[2]
    print(
        "Translating kraken2 annotations from %s, using metadata from the kraken2 database "
        "in %s; saving to %s" % (kraken_file, database_location, output_file)
    )
    translate_kraken2_annotations(
        annotation_file=kraken_file, kraken2_db=database_location, output=output_file
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
