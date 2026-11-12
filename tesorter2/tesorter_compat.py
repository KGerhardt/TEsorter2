"""
tesorter_compat.py — TEsorter-compatible CLI entry point.

Accepts the same command-line arguments as TEsorter and produces
output files in the same format and naming convention. Downstream
tools that depend on TEsorter's output structure can use TEsorter2
as a drop-in replacement.

Usage:
    TEsorter input.fasta -db rexdb -p 4
    TEsorter input.fasta -db rexdb -p 4
"""

import argparse
import logging
import os
import sys

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)

# Map TEsorter -db aliases to our aliases
DB_MAP = {
    "rexdb":         "rexdb",
    "rexdb-plant":   "rexdb",      # v4.0 plant-only (we use v4+metazoa)
    "rexdb-metazoa": "rexdb",      # metazoa-only (subset, use full)
    "gydb":          "gydb",
    "rexdb-pnas":    "tir",
    "rexdb-line":    "line",
    "sine":          "sine",
    # Deprecated v3 aliases -> map to current equivalents
    "rexdb-v3":       "rexdb",
    "rexdb-plantv3":  "rexdb",
    "rexdb-metazoav3":"rexdb",
}


# TEsorter's citation text, for -cite. TEsorter2 has no citation of its own
# yet; the databases are the ones TEsorter cites.
CITATION = """TEsorter2 builds on TEsorter. If you use it, please cite:
Zhang RG, Li GL, Wang XL et. al. TEsorter: an accurate and fast method to classify LTR retrotransposons in plant genomes [J]. Horticulture Research, 2022, 9: uhac017 [https://doi.org/10.1093/hr/uhac017]

If you use the REXdb database ('-db rexdb/rexdb-plant/rexdb-metazoa'), please cite:
Neumann P, Novak P, Hostakova N et. al. Systematic survey of plant LTR-retrotransposons elucidates phylogenetic relationships of their polyprotein domains and provides a reference for element classification [J]. Mobile DNA, 2019, 10: 1 https://doi.org/10.1186/s13100-018-0144-1

If you use the GyDB database ('-db gydb'), please cite:
Llorens C, Futami R, Covelli L et. al. The Gypsy Database (GyDB) of mobile genetic elements: release 2.0 [J]. Nucleic Acids Research, 2011, 39: 70-74 [https://doi.org/10.1093/nar/gkq1061]

If you use the AnnoSINE database ('-db sine'), please cite:
Li Y, Jiang N, Sun Y. AnnoSINE: a short interspersed nuclear elements annotation tool for plant genomes [J]. Plant Physiology, 2022, 188: 955-970 [http://doi.org/10.1093/plphys/kiab524]

If you use the LINE/RT database ('-db rexdb-line'), please cite:
Kapitonov VV, Tempel S, Jurka J. Simple and fast classification of non-LTR retrotransposons based on phylogeny of their RT domain protein sequences [J]. Gene, 2009, 448: 207-213 [http://doi.org/10.1016/j.gene.2009.07.019]

If you use the DNA/TIR database ('-db rexdb-pnas'), please cite:
Yuan YW, Wessler SR. The catalytic domain of all eukaryotic cut-and-paste transposase superfamilies [J]. Proceedings of the National Academy of Sciences, 2011, 108: 7884-7889 [http://doi.org/10.1073/pnas.1104208108]"""


def _version():
    try:
        from importlib.metadata import version
        return version("tesorter2")
    except Exception:
        return "unknown"


def parse_args(argv=None):
    """TEsorter 1.4.7 / 1.5.1's command line, flag for flag.

    Every option either version accepts parses here, so a pipeline written
    against TEsorter (EDTA, LTR_retriever, TEtrimmer) can call TEsorter2 in its
    place unchanged. Options with no TEsorter2 equivalent are accepted and
    reported, never rejected. Anything else is warned about and ignored rather
    than fatal, so a flag from a later TEsorter does not stop the caller.
    """
    parser = argparse.ArgumentParser(
        prog="TEsorter",
        description="TEsorter2 running in TEsorter-compatible mode. "
                    "Lineage-level classification of transposable elements "
                    "using conserved protein domains.",
    )
    parser.add_argument("-v", "--version", action="version",
                        version=f"%(prog)s (TEsorter2 {_version()}, TEsorter-compatible mode)")
    parser.add_argument("sequence", type=str,
                        help="Input TE/LTR or genome sequences in FASTA format [required]")
    parser.add_argument("-db", "--hmm-database", type=str, default="rexdb",
                        choices=list(DB_MAP.keys()),
                        help="The database name used [default: rexdb]")
    parser.add_argument("--db-hmm", type=str, default=None,
                        help="Custom HMM database file (overrides -db)")
    parser.add_argument("-st", "--seq-type", type=str, default="nucl",
                        choices=["nucl", "prot"],
                        help="'nucl' for DNA or 'prot' for protein [default: nucl]")
    parser.add_argument("-pre", "--prefix", type=str, default=None,
                        help="Output prefix [default: '{input}.{db}']")
    parser.add_argument("-fw", "--force-write-hmmscan", action="store_true",
                        default=False,
                        help="Accepted for compatibility; TEsorter2 always searches")
    parser.add_argument("-p", "--processors", type=int, default=4,
                        help="Processors to use [default: 4]")
    parser.add_argument("-tmp", "--tmp-dir", type=str, default=None,
                        help="Directory for temporary files")
    parser.add_argument("-cov", "--min-coverage", type=float, default=20,
                        help="Minimum HMM coverage (0-100) [default: 20]")
    parser.add_argument("-eval", "--max-evalue", type=float, default=1e-3,
                        help="Maximum E-value [default: 1e-3]")
    parser.add_argument("-prob", "--min-probability", type=float, default=0.5,
                        help="Minimum posterior probability [default: 0.5]")
    parser.add_argument("-score", "--min-score", type=float, default=0.1,
                        help="Minimum normalized score [default: 0.1]")
    parser.add_argument("-mask", type=str, nargs="+", default=None,
                        choices=["soft", "hard"],
                        help="Accepted for compatibility; masked sequences are not written")
    parser.add_argument("-nocln", "--no-cleanup", action="store_true",
                        default=False,
                        help="Accepted for compatibility; nothing to clean up")
    parser.add_argument("-cite", "--citation", action="store_true",
                        default=False, help="Print the citation and exit")

    element = parser.add_argument_group("ELEMENT mode (default)")
    element.add_argument("-dp2", "--disable-pass2", action="store_true",
                         default=False,
                         help="Do not run BLAST pass-2 classification")
    element.add_argument("-rule", "--pass2-rule", type=str, default="80-80-80",
                         help="Pass-2 rule [identity-coverage-length] [default: 80-80-80]")
    element.add_argument("-nolib", "--no-library", action="store_true",
                         default=False,
                         help="Do not generate RepeatMasker library file")
    element.add_argument("-norc", "--no-reverse", action="store_true",
                         default=False,
                         help="Do not reverse complement minus-strand sequences")

    genome = parser.add_argument_group("GENOME mode")
    genome.add_argument("-genome", action="store_true", default=False,
                        help="Input is genome sequences; runs `tesorter2 genome`")
    genome.add_argument("-win_size", type=int, default=int(270e3),
                        help="Accepted for compatibility; chromosomes are searched whole")
    genome.add_argument("-win_ovl", type=int, default=int(30e3),
                        help="Accepted for compatibility; chromosomes are searched whole")

    # -cite needs no input file (TEsorter itself still demands one).
    raw = sys.argv[1:] if argv is None else list(argv)
    if "-cite" in raw or "--citation" in raw:
        print(CITATION)
        sys.exit(0)

    args, unknown = parser.parse_known_args(argv)
    if unknown:
        log.warning("Ignoring arguments TEsorter2 does not recognise: %s",
                    " ".join(unknown))

    # As TEsorter: protein input has no pass-2 and no strand to reverse.
    if args.seq_type == "prot":
        args.disable_pass2 = True
        args.no_reverse = True
    try:
        args.p2_identity, args.p2_coverage, args.p2_length = (
            float(x) for x in args.pass2_rule.split("-"))
    except ValueError:
        parser.error(f"-rule must be identity-coverage-length, e.g. 80-80-80; got {args.pass2_rule!r}")

    if args.force_write_hmmscan:
        log.info("-fw: TEsorter2 keeps no hmmscan output to reuse; it always searches")
    if args.mask:
        log.warning("-mask %s: masked sequence output is not implemented in TEsorter2; "
                    "no masked file will be written", " ".join(args.mask))
    if args.genome and (args.win_size != int(270e3) or args.win_ovl != int(30e3)):
        log.info("-win_size/-win_ovl: TEsorter2 searches each chromosome whole; ignored")
    return args


def run_genome_mode(args, db_arg, outdir, file_prefix):
    """TEsorter's -genome, run as `tesorter2 genome`. Its outputs are TEsorter2's
    feature-level GFF3 and summary, not TEsorter's genome-mode files."""
    from . import pipeline
    log.info("-genome: running `tesorter2 genome`; outputs follow TEsorter2's "
             "genome mode, not TEsorter's")
    sys.argv = ["tesorter2", "genome", args.sequence, "-d", db_arg,
                "-p", str(args.processors), "-o", outdir, "--prefix", file_prefix]
    pipeline.main()


def main(argv=None):
    args = parse_args(argv)

    # Resolve database
    if args.db_hmm:
        db_arg = args.db_hmm
        db_name = os.path.splitext(os.path.basename(args.db_hmm))[0]
    else:
        db_arg = DB_MAP.get(args.hmm_database, args.hmm_database)
        db_name = args.hmm_database

    # Resolve prefix
    if args.prefix is None:
        prefix = f"{os.path.basename(args.sequence)}.{db_name}"
    else:
        prefix = args.prefix

    # Build output directory from prefix
    outdir = os.path.dirname(prefix) or "."
    file_prefix = os.path.basename(prefix)

    log.info(f"TEsorter2 (TEsorter-compatible mode)")
    log.info(f"Input: {args.sequence}")
    log.info(f"Database: {db_name} -> {db_arg}")
    log.info(f"Prefix: {prefix}")

    if args.genome:
        run_genome_mode(args, db_arg, outdir, file_prefix)
        return

    # Import and run the pipeline
    # We need to set up sys.path if running from the src directory
    src_dir = os.path.dirname(os.path.realpath(__file__))
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)

    from .hmm import peek_alphabet, load_hmms, AMINO_ALPHABET, DNA_ALPHABET
    from .search import build_sequence_block, legacy_search
    from .sequence import translate_fasta, open_input, clean_seq
    from .results import (create_db, store_sequences, store_legacy,
                         finalize_db)
    from .classifier import (classify_sequences, export_classification_tsv,
                            store_classifications, DB_CONFIGS)
    from .blast_pass2 import blast_pass2
    from .deconflict import load_hits

    import time
    t_start = time.time()

    # Resolve database path
    from .pipeline import resolve_db, DB_ALIASES
    try:
        db_path = resolve_db(db_arg)
    except FileNotFoundError:
        if args.db_hmm:
            db_path = args.db_hmm
        else:
            log.error(f"Database not found: {db_arg}")
            sys.exit(1)

    alphabet = peek_alphabet(db_path)

    # Create output database
    db_out = f"{prefix}.db"
    conn = create_db(db_out)

    # Read input
    fa = open_input(args.sequence)
    nucl_lengths = {rec.name: len(rec) for rec in fa}
    store_sequences(conn, nucl_lengths)
    log.info(f"Input: {len(nucl_lengths)} sequences")

    # Translate if needed
    if alphabet == AMINO_ALPHABET and args.seq_type == "nucl":
        aa_fasta = f"{prefix}.aa"
        if os.path.exists(aa_fasta + ".fxi"):
            os.remove(aa_fasta + ".fxi")
        translate_fasta(args.sequence, aa_fasta)
        seq_block = build_sequence_block(aa_fasta, AMINO_ALPHABET)
        seq_fasta = aa_fasta
    elif alphabet == DNA_ALPHABET:
        seq_block = build_sequence_block(args.sequence, DNA_ALPHABET)
        seq_fasta = args.sequence
    else:
        seq_block = build_sequence_block(args.sequence, AMINO_ALPHABET)
        seq_fasta = args.sequence

    # Search
    hmms = load_hmms(db_path)
    hits = legacy_search(hmms, seq_block)
    store_legacy(conn, hits, db_arg)
    run_mode = "default"

    # Classify
    config = DB_CONFIGS.get(db_arg)
    if config is None:
        # Try to match by name
        for k, v in DB_CONFIGS.items():
            if k in db_arg or db_arg in k:
                config = v
                break

    # No index build before the read below. This mode searches one database,
    # so `WHERE database = ?` matches essentially every row and an index on
    # that column only adds a rowid lookup per row. finalize_db builds them.
    # The caller's -cov/-eval/-prob/-score, for the classification and the
    # domain exports alike (classifier.apply_filters keyword names).
    filters = dict(min_cov=args.min_coverage, max_evalue=args.max_evalue,
                   min_acc=args.min_probability, min_norm_score=args.min_score)
    results, blast_cls = [], []
    if config:
        config = dict(config)
        config["_filters"] = filters
        db_hits = load_hits(db_out, table="legacy_hits", database=db_arg)
        if db_hits:
            # Drop-in TEsorter mode: keep raw domain-count clade voting so
            # output matches TEsorter exactly. The score-weighted vote is the
            # default only in the main pipeline.py CLI.
            results = classify_sequences(db_hits, config, compat_voting=True)
            store_classifications(conn, results, database=db_arg, mode=run_mode)

            # Export TEsorter-format cls.tsv
            cls_out = f"{prefix}.cls.tsv"
            export_classification_tsv(results, cls_out)
            log.info(f"Classification: {len(results)} sequences -> {cls_out}")

            # BLAST pass-2
            if not args.disable_pass2 and args.seq_type == "nucl":
                hmm_cls = {r["id"]: r for r in results}
                blast_cls = blast_pass2(
                    args.sequence, conn,
                    hmm_classifications=hmm_cls,
                    seq_type="nucl",
                    n_processors=args.processors,
                    min_identity=args.p2_identity,
                    min_coverage=args.p2_coverage,
                    min_length=args.p2_length,
                    outdir=args.tmp_dir or os.path.dirname(prefix) or ".",
                )

                if blast_cls:
                    store_classifications(conn, blast_cls, database="blast_pass2",
                                          mode=run_mode)
                    all_results = results + blast_cls
                    export_classification_tsv(all_results, cls_out)
                    log.info(f"BLAST pass-2: {len(blast_cls)} additional -> {cls_out}")

    # Generate TEsorter-format output files
    if config and results:
        from .tesorter_output import generate_all_outputs
        all_cls = results + blast_cls
        generate_all_outputs(
            conn, prefix, db_arg, args.sequence,
            aa_fasta if alphabet == AMINO_ALPHABET and args.seq_type == "nucl" else None,
            nucl_lengths, all_cls,
            seq_type=args.seq_type,
            no_reverse=args.no_reverse,
            no_library=args.no_library,
            filters=filters,
        )

    finalize_db(conn)

    t_end = time.time()
    log.info(f"Done in {t_end - t_start:.1f}s")
    log.info(f"Results: {db_out}")

    conn.close()


if __name__ == "__main__":
    main()
