"""Command-line entry for metamalevich."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

from metamalevich import __version__
from metamalevich.baseline import run_pipeline


def main(argv: list[str] | None = None) -> int:
    """Parse CLI arguments and run the toy pipeline or a benchmark."""
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["predict"]:
        return _predict(argv[1:])
    parser = argparse.ArgumentParser(
        prog="metamalevich",
        description="Reprofile an existing MetaMetro graph with metamalevich predict --help, or run a benchmark.",
    )
    parser.add_argument("--version", action="store_true", help="print version and exit")
    parser.add_argument("-o", "--output", default="-", help="output path or - for stdout")
    parser.add_argument(
        "command",
        nargs="?",
        choices=["bench", "pipeline", "solve"],
        help="bench scores samovar10; solve builds MetaMetro benches and resolves their colours",
    )
    parser.add_argument("--data-root", default=".", help="directory that contains samovar10")
    parser.add_argument("--dataset", action="append", dest="datasets", help="dataset name; repeat to run several")
    parser.add_argument("--benchmark", default="benchmark", help="directory for hypothesis outputs")
    parser.add_argument(
        "--intermediate",
        default="intermediate",
        help="directory for reusable Kraken counts, k-mer edges, and ToCUMG files",
    )
    parser.add_argument(
        "--max-nodes",
        type=int,
        default=2000,
        help="bench: maximum number of contigs accepted by kmer_knn (default: 2000)",
    )
    parser.add_argument(
        "--metametro-bench",
        type=Path,
        default=None,
        help="MetaMetro benchbuild directory whose ToCUMG this run should read",
    )
    parser.add_argument(
        "--colouring",
        action="append",
        dest="colourings",
        help=(
            "solve: MetaMetro colouring name to build; repeat. "
            "metametro-bench mode: colouring or namespace to keep; repeat (default: all layers). "
            "bench and pipeline ignore it: samovar10 uses only its own Kraken palette"
        ),
    )
    parser.add_argument(
        "--bench",
        action="append",
        dest="benches",
        help="MetaMetro bench name for solve; repeat. Legacy names such as phage_10 are accepted",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="Assemble an external MetaMetro bench. Phage benches also assemble when samovar, MEGAHIT, and the genome FASTA files are already present",
    )
    parser.add_argument(
        "--workdir",
        type=Path,
        default=None,
        help="Directory for solve benchbuild output. Default: a temporary directory",
    )
    for flag, what in (
        ("--kraken-db", "Kraken2 database"),
        ("--kraken-output", "Kraken2 per-sequence output whose ids are CFA node ids"),
        ("--kaiju-db", "Kaiju database"),
        ("--kaiju-output", "Kaiju per-sequence output whose ids are CFA node ids"),
        ("--metax-db", "Metax database (mxi or metax_db.json)"),
        ("--metax-dmp-dir", "NCBI taxdump directory for Metax"),
        ("--metax-output", "Metax classification file (.classify.txt.gz or .classify.txt)"),
    ):
        parser.add_argument(flag, type=Path, default=None, help=f"solve: {what}, passed to MetaMetro build()")
    parser.add_argument(
        "--resolver",
        default="genus_plurality",
        choices=["genus_plurality", "gated_neighbour", "probability_sum", "hard", "path_consensus"],
        help="solve: resolver run on the kraken2 taxa. Default: genus_plurality",
    )
    parser.add_argument(
        "--rank",
        default="species",
        choices=["genus", "species", "family", "deepest"],
        help="solve: rank used as the primary gold score. Default: species. deepest scores each call at the deepest rank that call supports",
    )
    parser.add_argument(
        "--taxdump",
        type=Path,
        default=None,
        help="solve: NCBI TAXDUMP directory (nodes.dmp, names.dmp). Default: $TAXDUMP",
    )
    parser.add_argument(
        "--community-work",
        type=Path,
        default=None,
        help="solve: existing community work directory with megahit/assembly.fastg, sim genomes, and Kraken2 contig output",
    )
    parser.add_argument(
        "--accessions",
        type=Path,
        default=None,
        help="solve: accession pin for --community-work. Default: accessions.tsv beside that work directory",
    )
    args = parser.parse_args(argv)
    if args.version:
        print(__version__)
        return 0
    if args.command == "solve":
        return _solve(args)
    if args.metametro_bench is not None:
        from metamalevich.tocumg import load_selected

        from metametro.bench import load_bench_cdbg
        from metametro.bench.colourings import colouring_namespace, registered_names
        from metametro.errors import ContractError

        from metamalevich.colourings_used import (
            describe_colourings,
            load_bench_manifest,
            resolve_bench_tokens,
        )

        bench_dir = Path(args.metametro_bench)
        try:
            full = load_bench_cdbg(bench_dir)
            present = {str(row["namespace"]) for row in full.colors or []}
            kept: list[str] = []
            for token in args.colourings or []:
                mapped = colouring_namespace(token)
                namespace = mapped if mapped else token
                if token not in registered_names() and namespace not in present:
                    raise ValueError(
                        f"unknown colouring or namespace {token!r} in {bench_dir}; "
                        f"namespaces on the graph: {', '.join(sorted(present)) or '(none)'}"
                    )
                if namespace not in present:
                    raise ValueError(
                        f"colouring {token!r} leaves an empty layer: namespace {namespace!r} "
                        f"has no colours in {bench_dir}"
                    )
                kept.append(namespace)
            graph = load_selected(bench_dir, args.colourings)
        except (ValueError, FileNotFoundError, ContractError, OSError) as exc:
            print(exc, file=sys.stderr)
            return 1
        namespaces = sorted({row["namespace"] for row in graph.colors or []})
        manifest = load_bench_manifest(bench_dir)
        if args.colourings:
            used_names = resolve_bench_tokens(args.colourings, manifest)
        else:
            used_names = [str(name) for name in (manifest or {}).get("colourings") or []] or namespaces
        summary = {
            "status": "ok",
            "ok": True,
            "input_path": str(args.metametro_bench),
            "n_unitigs": len(graph.unitigs),
            "n_links": len(graph.links),
            "namespaces": namespaces,
            "colourings": list(args.colourings or []),
            "colourings_used": describe_colourings(
                used_names,
                colors=full.colors,
                manifest=manifest,
                assume_defaults=False,
            ),
        }
        _emit(json.dumps(summary, indent=2), args.output)
        return 0
    if args.command in {"bench", "pipeline"}:
        from metamalevich.bench import DATASETS, run_benchmark

        names = args.datasets or list(DATASETS)
        try:
            summary = run_benchmark(
                Path(args.data_root),
                names,
                Path(args.benchmark),
                intermediate=Path(args.intermediate),
                max_nodes=args.max_nodes,
            )
        except ValueError as exc:
            print(exc, file=sys.stderr)
            return 2
        text = json.dumps({"status": "ok", "ok": True, "input_path": args.data_root, **summary}, indent=2, default=str)
        _emit(text, args.output)
        return 0
    result = run_pipeline(None)
    _emit(json.dumps(result, indent=2), args.output)
    return 0


def _predict(argv: list[str]) -> int:
    """Parse only prediction inputs, keeping builder and scoring flags out."""
    from metametro.errors import ContractError
    from metamalevich.predict import CLASSIFIERS, METHODS, predict

    parser = argparse.ArgumentParser(prog="metamalevich predict", allow_abbrev=False)
    parser.add_argument("--metametro-bench", type=Path, required=True, help="existing MetaMetro bench directory")
    parser.add_argument("--colouring", choices=CLASSIFIERS, action="append", required=True,
                        help="classifier namespace to pool, repeat once per layer")
    parser.add_argument("--resolver", choices=METHODS, default="gated_neighbour",
                        help="prediction rule (default: gated_neighbour)")
    parser.add_argument("--similarities", type=Path, help="hybrid: symmetric unitig cosine TSV")
    parser.add_argument("--taxdump", type=Path, help="hybrid: NCBI nodes.dmp or its directory")
    parser.add_argument("-o", "--output", default="-", help="JSON file or - for stdout")
    args = parser.parse_args(argv)
    try:
        result = predict(args.metametro_bench, args.colouring, args.resolver,
                         similarities=args.similarities, taxdump=args.taxdump)
        _emit(json.dumps(result, indent=2, allow_nan=False), args.output)
    except (ContractError, ValueError, OSError) as exc:
        print(exc, file=sys.stderr)
        return 1
    return 0


def _solve(args: argparse.Namespace) -> int:
    """Build the requested MetaMetro benches and print the solve summary."""
    from metametro.errors import ContractError

    from metamalevich.solve import solve_benches

    if args.community_work is not None:
        return _solve_community(args)
    if not args.benches:
        print("solve requires at least one --bench name", file=sys.stderr)
        return 2
    options = {
        "execute": args.execute,
        "kraken_db": args.kraken_db,
        "kraken_output": args.kraken_output,
        "kaiju_db": args.kaiju_db,
        "kaiju_output": args.kaiju_output,
        "metax_db": args.metax_db,
        "metax_dmp_dir": args.metax_dmp_dir,
        "metax_output": args.metax_output,
        "taxdump": args.taxdump,
        "resolver": args.resolver,
        "rank": args.rank,
    }
    try:
        if args.workdir is None:
            with tempfile.TemporaryDirectory(prefix="metamalevich-solve-") as tmp:
                summary = solve_benches(args.benches, Path(tmp), args.colourings, **options)
        else:
            summary = solve_benches(args.benches, args.workdir, args.colourings, **options)
    except (ValueError, FileNotFoundError, ContractError) as exc:
        print(exc, file=sys.stderr)
        return 1
    _emit(json.dumps(summary, indent=2), args.output)
    return 0 if summary["ok"] else 1


def _solve_community(args: argparse.Namespace) -> int:
    """Colour an existing community work directory and print the solve summary."""
    from metametro.errors import ContractError

    from metamalevich.community_solve import solve_community_work

    work = Path(args.community_work)
    accessions = args.accessions if args.accessions is not None else work.parent / "accessions.tsv"
    colourings = tuple(args.colourings) if args.colourings else None
    try:
        if args.workdir is None:
            with tempfile.TemporaryDirectory(prefix="metamalevich-community-") as tmp:
                summary = solve_community_work(
                    work,
                    Path(tmp) / "bench",
                    accessions=accessions,
                    colourings=colourings,
                    resolver=args.resolver,
                    rank=args.rank,
                    kraken_output=args.kraken_output,
                    kaiju_output=args.kaiju_output,
                )
        else:
            summary = solve_community_work(
                work,
                Path(args.workdir),
                accessions=accessions,
                colourings=colourings,
                resolver=args.resolver,
                rank=args.rank,
                kraken_output=args.kraken_output,
                kaiju_output=args.kaiju_output,
            )
    except (ValueError, FileNotFoundError, ContractError) as exc:
        print(exc, file=sys.stderr)
        return 1
    _emit(json.dumps(summary, indent=2), args.output)
    return 0 if summary["ok"] else 1


def _emit(text: str, output: str) -> None:
    if output in {"", "-"}:
        print(text)
    else:
        with open(output, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    raise SystemExit(main())


