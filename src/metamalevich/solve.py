"""Build a MetaMetro bench and run one resolver on its taxonomic colour layer.

The resolver reads taxa only from the ``kraken2`` namespace, whose colour
values are NCBI taxon ids, checked against an NCBI TAXDUMP. Each solved bench
gets per-unitig assignments and a length-weighted profile. Gold labels are
read from ``ground_truth/`` with MetaMetro ``load_bench_gold`` only after the
resolver has run, and only to score it.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Sequence

from metamalevich.evaluate import (
    DEFAULT_SOLVE_RANK,
    PRIMARY_RANK,
    SOLVE_RANK_CHOICES,
    abundance_scores,
    classification_scores,
    rank_metrics,
)
from metamalevich.genus_plurality import genus_plurality
from metamalevich.resolve import argmax_taxon, resolve
from metamalevich.taxonomy import Taxonomy, parse_taxdump
from metamalevich.colourings_used import describe_colourings, load_bench_manifest
from metamalevich.tocumg import load_selected

TAXONOMIC_COLOURING = "kraken2"
TAXONOMIC_NAMESPACE = "kraken2"
TAXONOMIC_COLOURINGS = ("kraken2", "metax")
SOLVE_COLOURINGS = (TAXONOMIC_COLOURING, "composition_kmeans", "decaying")
RESOLVERS = ("genus_plurality", "gated_neighbour", "probability_sum", "hard", "path_consensus")
RESOLVER = RESOLVERS[0]
GOLD_NAMESPACE = "taxon"
_PHAGE_PREFIX = "phage_species_5"
# A broken MetaMetro pin (ContractError/ValueError or missing file) fails only its own bench.
_PIN_ERRORS = (ValueError, OSError)
_BUILD_ERRORS = (ValueError, OSError, RuntimeError)
_PHAGE_PROGRAMS = ("samovar", "megahit", "megahit_toolkit")


def solve_benches(
    names: Sequence[str],
    workdir: Path,
    colourings: Sequence[str] | None = None,
    *,
    execute: bool = False,
    kraken_db: Path | None = None,
    kraken_output: Path | None = None,
    kaiju_db: Path | None = None,
    kaiju_output: Path | None = None,
    metax_db: Path | None = None,
    metax_dmp_dir: Path | None = None,
    metax_output: Path | None = None,
    taxdump: Path | None = None,
    resolver: str = RESOLVER,
    rank: str = DEFAULT_SOLVE_RANK,
) -> dict:
    """Build each bench name and resolve the ones that have a ToCUMG.

    Without ``colourings``, MetaMetro builds every bench with its default
    colouring set (``colourings=None``), so a default build can match
    ``canonical_identity``; each built row records ``identity_as_built`` and
    ``identity_canonical``. With ``colourings``, MetaMetro builds exactly that
    set (#199). The resolver then loads the built layers among ``kraken2``,
    composition k-means, and the decaying neighbour signal, or the requested
    set. ``kraken2`` is the taxonomic layer and is
    required. The classifier paths go to MetaMetro ``build()`` unchanged, so
    one ``kraken_output`` serves every bench in the call. ``taxdump`` is an
    NCBI TAXDUMP directory (``nodes.dmp``, ``names.dmp``); it defaults to the
    ``TAXDUMP`` environment variable. Without either, a bench whose kraken2
    layer comes from a MetaMetro pin uses the trimmed TAXDUMP pinned beside it
    (``metametro.bench.kraken_pin.pinned_taxdump``). Explicit ``kraken_output``
    or ``kraken_db`` disables the pin, so a TAXDUMP must then be given. Each
    bench row records ``kraken2_input`` (``given`` or ``metametro_pin``),
    ``kraken_pin_index`` for a pin, and, for a bench that is built,
    ``taxdump`` with ``taxdump_source`` (``cli``, ``env``, or ``pin``).

    A bench has a kraken2 input when ``kraken_output`` or ``kraken_db`` is
    given, or when MetaMetro pins a Kraken2 output for it
    (``metametro.bench.kraken_pin.kraken_pin``, as for ``phage_10``); MetaMetro
    then paints the layer from the pin itself. Without either, an in-process
    bench, or an external bench that would be assembled, is skipped with a
    reason. An
    external bench such as ``phage_10`` is assembled when ``execute`` is set,
    or when MetaMetro's own checks find its pinned genomes and programs.
    Otherwise the bench records its contract, ``missing`` lists the errors
    MetaMetro raised (with the ``metametro benchfetch`` command for missing
    genomes), and ``solved`` is false.

    ``resolver`` is one of ``RESOLVERS`` (default ``genus_plurality``). A
    solved bench writes ``assignments.tsv`` and ``profile.tsv`` under
    ``<workdir>/solve/<bench>/``. ``metrics`` scores the resolved argmax
    against the bench gold ``taxon`` labels when those labels are NCBI taxon
    ids; otherwise ``metrics`` is null and ``metrics_reason`` says why.

    ``solved`` is true only when ``metrics`` is not null. ``metrics`` is null
    when the bench has no gold taxon labels, the labels are bench names, none
    of the gold taxon ids is in the loaded TAXDUMP, or MetaMetro refuses the
    gold digest (``metrics_reason`` starts with ``gold digest check failed``).
    Every built bench writes ``<workdir>/solve/<bench>/metrics.json``
    (``resolver``, ``metrics``, ``metrics_reason``), also when ``metrics`` is
    null. ``metrics.profile_genus`` holds ``l1``, ``bray_curtis``, ``pearson``,
    ``spearman``, ``r2``, ``presence_f1``, ``presence_precision``,
    ``presence_recall``, and ``jaccard`` (via ``metametro.bench.scoring``) of
    the length-weighted genus profile against gold, on the unitigs whose gold
    has a genus ancestor; it is null, with ``profile_genus_reason``, when no
    gold label has one. ``metrics.exact`` adds ``l1``, ``bray_curtis``, and
    ``jaccard`` on exact taxon ids. For a TAXDUMP from
    ``taxdump`` or the environment the summary and each built row record
    ``taxdump_path`` and ``taxdump_sha256``; a pinned TAXDUMP records them on
    the row only. A ``build()`` failure or an unexpected build status becomes
    an error row for that bench only; the other benches still run.
    """
    from metametro.bench.build import build
    from metametro.bench.registry import resolve

    if resolver not in RESOLVERS:
        raise ValueError(f"unknown resolver {resolver}; choose one of {', '.join(RESOLVERS)}")
    if rank not in SOLVE_RANK_CHOICES:
        raise ValueError(f"unknown solve rank {rank}; choose one of {', '.join(SOLVE_RANK_CHOICES)}")
    requested = [str(name) for name in names]
    if not requested:
        raise ValueError("solve requires at least one bench name")
    layers = tuple(str(name) for name in (colourings or SOLVE_COLOURINGS))
    if not layers:
        raise ValueError("solve requires at least one colouring")
    taxonomic_layer = next((name for name in layers if name in TAXONOMIC_COLOURINGS), None)
    if taxonomic_layer is None:
        raise ValueError(
            f"solve requires a taxonomic colouring ({', '.join(TAXONOMIC_COLOURINGS)}); "
            f"got {', '.join(layers)}"
        )
    has_kraken = kraken_output is not None or kraken_db is not None
    has_metax = metax_output is not None or metax_db is not None
    if taxdump is not None:
        chosen, taxdump_source = taxdump, "cli"
    elif os.environ.get("TAXDUMP"):
        chosen, taxdump_source = os.environ["TAXDUMP"], "env"
    else:
        chosen, taxdump_source = None, None
    if taxonomic_layer == "kraken2" and has_kraken and chosen is None:
        for name in requested:
            try:
                has_pin = _kraken_pin_index(name) is not None
            except _PIN_ERRORS as exc:
                raise ValueError(
                    f"MetaMetro Kraken2 pin for {resolve(name).name} is invalid ({exc}); "
                    "pass --taxdump for your own index"
                ) from exc
            if has_pin:
                raise ValueError(
                    f"explicit --kraken-output/--kraken-db disables the MetaMetro pin for "
                    f"{resolve(name).name}; pass --taxdump for your own index"
                )
    taxonomy: Taxonomy | None = None
    taxdump_path: str | None = None
    taxdump_sha256: str | None = None
    if (taxonomic_layer == "kraken2" and has_kraken) or (taxonomic_layer == "metax" and has_metax) or chosen is not None:
        taxonomy = _load_taxdump(chosen)
        taxdump_path, taxdump_sha256 = _taxdump_provenance(Path(chosen))
    classifiers = {
        "kraken_db": kraken_db,
        "kraken_output": kraken_output,
        "kaiju_db": kaiju_db,
        "kaiju_output": kaiju_output,
        "metax_db": metax_db,
        "metax_dmp_dir": metax_dmp_dir,
        "metax_output": metax_output,
    }
    root = Path(workdir)
    root.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    for name in requested:
        spec = resolve(name)
        destination = root / spec.name
        missing = _phage_preflight(spec)
        run_execute = bool(execute) or (spec.name.startswith(_PHAGE_PREFIX) and not missing)
        will_build = spec.kind == "inprocess" or run_execute
        if taxonomic_layer == "kraken2":
            try:
                pin_index = None if has_kraken else _kraken_pin_index(spec.name)
            except _PIN_ERRORS as exc:
                rows.append(_error_row(name, spec.name, f"MetaMetro Kraken2 pin: {exc}"))
                continue
            pinned = pin_index is not None
            if not (has_kraken or pinned) and will_build:
                row = {
                    "bench": name,
                    "canonical_name": spec.name,
                    "build_status": "skipped",
                    "solved": False,
                    "skipped": (
                        f"no kraken2 input for {spec.name}: no kraken_output or kraken_db "
                        "(--kraken-output, --kraken-db) was given, and MetaMetro pins no Kraken2 "
                        "output for this bench"
                    ),
                }
                if missing:
                    row["missing"] = missing
                rows.append(row)
                continue
        else:
            pin_index = None
            pinned = False
            if not has_metax and will_build:
                row = {
                    "bench": name,
                    "canonical_name": spec.name,
                    "build_status": "skipped",
                    "solved": False,
                    "skipped": (
                        f"no metax input for {spec.name}: no metax_output or metax_db "
                        "(--metax-output, --metax-db) was given"
                    ),
                }
                if missing:
                    row["missing"] = missing
                rows.append(row)
                continue
        bench_taxonomy, bench_source = taxonomy, taxdump_source
        bench_taxdump_path, bench_taxdump_sha256 = taxdump_path, taxdump_sha256
        if will_build and bench_taxonomy is None:
            try:
                bench_taxonomy, bench_source = _pinned_taxonomy(spec.name), "pin"
                pin_dir = _pinned_taxdump_dir(spec.name)
                if pin_dir is not None:
                    bench_taxdump_path, bench_taxdump_sha256 = _taxdump_provenance(pin_dir)
            except _PIN_ERRORS as exc:
                rows.append(_error_row(name, spec.name, f"MetaMetro pinned TAXDUMP: {exc}"))
                continue
        # Without --colouring, MetaMetro's default colouring set, so a default
        # build can match its canonical identity. With --colouring, MetaMetro
        # builds exactly the requested set (#199), so a registered colouring
        # outside the default set is built instead of skipped.
        build_colourings = None if colourings is None else layers
        try:
            result = build(
                name,
                outdir=destination,
                colourings=build_colourings,
                execute=run_execute,
                **classifiers,
            )
        except _BUILD_ERRORS as exc:
            rows.append(_error_row(name, spec.name, f"MetaMetro build failed: {exc}"))
            continue
        row = {
            "bench": name,
            "canonical_name": result.spec.name,
            "build_status": result.status,
            "solved": False,
            "colourings": list(result.colourings),
            "build_options": {
                "colourings": None if build_colourings is None else list(build_colourings),
                "execute": run_execute,
            },
            "colourings_used": describe_colourings(list(result.colourings)),
            "identity_canonical": _canonical_identity(result.spec.name),
        }
        if result.status == "built":
            row["identity_as_built"] = result.identity
            canonical = row["identity_canonical"]
            # None when MetaMetro pins no canonical identity for this bench.
            row["identity_match"] = None if canonical is None else result.identity == canonical
        if taxonomic_layer == "kraken2":
            if has_kraken:
                row["kraken2_input"] = "given"
            elif pinned:
                row["kraken2_input"] = "metametro_pin"
                row["kraken_pin_index"] = pin_index
        elif has_metax:
            row["metax_input"] = "given"
        if will_build and bench_taxonomy is not None:
            row["taxdump"] = bench_taxonomy.version
            row["taxdump_source"] = bench_source
            row["taxdump_path"] = bench_taxdump_path
            row["taxdump_sha256"] = bench_taxdump_sha256
        if result.status == "built":
            if bench_taxonomy is None:
                raise ValueError(f"{name} was built without a TAXDUMP")
            applied = set(result.colourings)
            skipped = [layer for layer in layers if layer not in applied]
            try:
                row.update(
                    _resolve_built(
                        result.outdir,
                        [layer for layer in layers if layer in applied],
                        bench_taxonomy,
                        resolver,
                        root / "solve" / spec.name,
                        rank,
                        colourings_used=list(result.colourings),
                        colourings_requested=list(layers),
                        taxonomic_namespace=taxonomic_layer,
                    )
                )
            except _BUILD_ERRORS as exc:
                if not _is_empty_layer_error(exc):
                    raise
                # A built bench whose selected layer is empty or unreadable fails
                # only its own row, with a JSON summary (#199).
                from metametro.bench import load_bench_cdbg

                try:
                    full_colors = load_bench_cdbg(Path(result.outdir)).colors
                except Exception:
                    full_colors = None
                row.update(
                    {
                        "build_status": "error",
                        "solved": False,
                        "error": f"{spec.name}: {exc}",
                        "colourings_used": describe_colourings(
                            list(result.colourings),
                            requested=list(layers),
                            colors=full_colors,
                            manifest=load_bench_manifest(Path(result.outdir)),
                        ),
                    }
                )
                rows.append(row)
                continue
            if skipped:
                row["colourings_skipped"] = skipped
                row["colourings_skipped_reason"] = (
                    f"MetaMetro's default build of {spec.name} did not apply {', '.join(skipped)}; "
                    "solve builds with colourings=None, so a layer outside the default set, or one "
                    "that cannot run on this bench, is never built"
                )
        elif result.status == "contract":
            row["missing"] = missing
            # A contract row says which TAXDUMP would have been used; null when
            # none was resolved before the build stopped.
            row["taxdump"] = bench_taxonomy.version if bench_taxonomy is not None else None
            row["taxdump_source"] = bench_source if bench_taxonomy is not None else None
            row["taxdump_path"] = bench_taxdump_path if bench_taxonomy is not None else None
            row["taxdump_sha256"] = bench_taxdump_sha256 if bench_taxonomy is not None else None
        else:
            rows.append(_error_row(name, result.spec.name, f"unexpected build status: {result.status}"))
            continue
        rows.append(row)
    version = _metametro_version()
    commit = _metametro_commit()
    for row in rows:
        row["metametro_version"] = version
        row["metametro_commit"] = commit
    solved = [row for row in rows if row["solved"]]
    skipped_rows = [row for row in rows if row["build_status"] == "skipped"]
    unresolved_graph = [
        row["bench"] for row in rows if row["build_status"] == "built" and not row["solved"]
    ]
    errors = [row for row in rows if row["build_status"] == "error"]
    unbuilt = [row for row in rows if row["build_status"] not in {"built", "skipped"}]
    # A built bench that lost a requested colouring is not a full solve.
    layer_gaps = [row for row in rows if row["build_status"] == "built" and row.get("colourings_skipped")]
    # A requested bench that was not built (contract, error) or was built
    # without a requested layer is never masked by a skipped or solved neighbour.
    ok = (
        not unresolved_graph
        and not errors
        and not unbuilt
        and not layer_gaps
        and bool(solved or skipped_rows)
    )
    if not ok:
        status = "incomplete"
    elif solved:
        status = "ok"
    else:
        status = "skipped"
    summary = {
        "status": status,
        "ok": ok,
        "resolver": resolver,
        "rank": rank,
        "taxonomic_layer": taxonomic_layer,
        "colourings": list(layers),
        "colourings_used": _merge_used(rows),
        "benches": rows,
    }
    if taxonomy is not None:
        summary["taxdump"] = taxonomy.version
        summary["taxdump_source"] = taxdump_source
        summary["taxdump_path"] = taxdump_path
        summary["taxdump_sha256"] = taxdump_sha256
    return summary


def _error_row(bench: str, canonical_name: str, message: str) -> dict:
    """Row for a bench that stopped before its build; other benches still run."""
    return {
        "bench": bench,
        "canonical_name": canonical_name,
        "build_status": "error",
        "solved": False,
        "error": message,
    }


def _load_taxdump(path: Path | str | None) -> Taxonomy:
    """NCBI TAXDUMP from ``--taxdump`` or ``TAXDUMP``. Stop if neither is set."""
    if not path:
        raise ValueError(
            "solve needs an NCBI TAXDUMP directory for the kraken2 layer: "
            "pass taxdump (--taxdump) or set TAXDUMP"
        )
    return parse_taxdump(Path(path))


def _taxdump_provenance(directory: Path) -> tuple[str, str]:
    """Resolved path and SHA-256 over ``nodes.dmp`` and ``names.dmp``."""
    resolved = Path(directory).resolve()
    digest = hashlib.sha256()
    for filename in ("nodes.dmp", "names.dmp"):
        digest.update(filename.encode("ascii"))
        digest.update(b"\0")
        with (resolved / filename).open("rb") as handle:
            for chunk in iter(lambda: handle.read(65536), b""):
                digest.update(chunk)
        digest.update(b"\0")
    return str(resolved), digest.hexdigest()


def _pinned_taxdump_dir(bench: str) -> Path | None:
    """Directory of MetaMetro's pinned TAXDUMP for ``bench``, or None."""
    from metametro.bench.kraken_pin import kraken_pin, pinned_taxdump

    found = kraken_pin(bench)
    if found is None:
        return None
    directory = pinned_taxdump(bench)
    return Path(directory) if directory is not None else None


def _pinned_taxonomy(bench: str) -> Taxonomy:
    """The trimmed TAXDUMP MetaMetro pins beside ``bench``'s Kraken2 output.

    Used only when no TAXDUMP was given and the bench's kraken2 layer comes
    from that pin. The version is ``<Kraken2 index name>-<bench>``.
    """
    from metametro.bench.kraken_pin import kraken_pin, pinned_taxdump

    found = kraken_pin(bench)
    directory = pinned_taxdump(bench) if found is not None else None
    if directory is None:
        raise ValueError(
            f"{bench} has no TAXDUMP: pass taxdump (--taxdump) or set TAXDUMP; "
            "MetaMetro pins no TAXDUMP for this bench"
        )
    index = (found[1].get("index") or {}).get("name") or "kraken2_pin"
    return parse_taxdump(Path(directory), version=f"{index}-{found[1].get('bench', bench)}")


def _kraken_pin_index(bench: str) -> str | None:
    """Kraken2 index name of the output MetaMetro pins for ``bench``, or None without a pin.

    ``kraken_pin`` checks the pinned output against its SHA-256.
    """
    from metametro.bench.kraken_pin import kraken_pin

    found = kraken_pin(bench)
    if found is None:
        return None
    return str((found[1].get("index") or {}).get("name") or "unknown")


def _resolve_built(
    outdir: Path,
    colourings: Sequence[str],
    taxonomy: Taxonomy,
    resolver: str,
    destination: Path,
    rank: str = DEFAULT_SOLVE_RANK,
    colourings_used: Sequence[str] | None = None,
    colourings_requested: Sequence[str] | None = None,
    taxonomic_namespace: str | None = None,
) -> dict:
    """Run ``resolver`` on the taxonomic layer (``kraken2`` or ``metax``) of one built ToCUMG."""
    graph = load_selected(outdir, colourings)
    namespaces = sorted({str(row["namespace"]) for row in graph.colors or []})
    tax_ns = taxonomic_namespace
    if tax_ns is None:
        tax_ns = next((str(name) for name in colourings if str(name) in TAXONOMIC_COLOURINGS), None)
    if tax_ns is None:
        tax_ns = next((ns for ns in namespaces if ns in TAXONOMIC_COLOURINGS), TAXONOMIC_NAMESPACE)
    if tax_ns not in namespaces:
        raise ValueError(
            f"{outdir} has no {tax_ns} colours; namespaces: {', '.join(namespaces) or '(none)'}"
        )
    distributions = _colour_distributions(graph, namespace=tax_ns)
    taxa = sorted({taxon for weights in distributions.values() for taxon in weights})
    unknown = [taxon for taxon in taxa if taxon not in taxonomy.by_id]
    if unknown:
        shown = ", ".join(str(taxon) for taxon in unknown[:10])
        raise ValueError(
            f"{outdir}: {len(unknown)} {tax_ns} taxon ids are not in TAXDUMP {taxonomy.version}: {shown}"
        )
    coloured = sum(1 for weights in distributions.values() if weights)
    if coloured == 0:
        raise ValueError(f"{outdir}: the {tax_ns} layer colours no unitig")
    edges = [
        {
            "edge_id": link.link_id,
            "source": link.source,
            "target": link.target,
            "weight": 1.0,
        }
        for link in graph.links
    ]
    lengths = {unitig.unitig_id: len(unitig.sequence) for unitig in graph.unitigs}
    if resolver == "genus_plurality":
        resolved = genus_plurality(distributions, edges, taxonomy, lengths=lengths)
    else:
        resolved = resolve(distributions, edges, resolver)
    profile = _length_profile(resolved, lengths)
    destination.mkdir(parents=True, exist_ok=True)
    assignments_path = destination / "assignments.tsv"
    profile_path = destination / "profile.tsv"
    _write_assignments(assignments_path, resolved, lengths, taxonomy)
    _write_profile(profile_path, profile, taxonomy, resolver)
    metrics, reason = _gold_metrics(outdir, graph, resolved, taxonomy, lengths, rank)
    metrics_path = destination / "metrics.json"
    from metametro.bench import load_bench_cdbg

    full_colors = load_bench_cdbg(Path(outdir)).colors
    used = describe_colourings(
        [str(name) for name in (colourings_used if colourings_used is not None else colourings)],
        requested=colourings_requested,
        colors=full_colors,
        manifest=load_bench_manifest(Path(outdir)),
    )
    metrics_payload = {
        "resolver": resolver,
        "colourings_used": used,
        "metrics": metrics,
        "metrics_reason": reason,
    }
    metrics_path.write_text(json.dumps(metrics_payload, indent=2) + "\n", encoding="utf-8")
    run_manifest_path = destination / "manifest.json"
    run_manifest_path.write_text(
        json.dumps(
            {
                "tool": "metamalevich",
                "bench_dir": str(outdir),
                "resolver": resolver,
                "rank": rank,
                "colourings_requested": [str(name) for name in colourings],
                "colourings_used": used,
                "namespaces_loaded": namespaces,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    row = {
        "solved": metrics is not None,
        "n_unitigs": len(graph.unitigs),
        "n_links": len(graph.links),
        "n_coloured_unitigs": coloured,
        "n_taxa": len(taxa),
        "namespaces": namespaces,
        "assignments": str(assignments_path),
        "profile": str(profile_path),
        "metrics_path": str(metrics_path),
        "run_manifest": str(run_manifest_path),
        "colourings_used": used,
        "profile_fractions": {str(taxon): fraction for taxon, fraction in profile.items()},
        "metrics": metrics,
    }
    if metrics is None:
        row["metrics_reason"] = reason
    return row


def _length_profile(
    resolved: dict[str, dict[int, float]], lengths: dict[str, int]
) -> dict[int, float]:
    """Length-weighted sum of resolved distributions. Unresolved length is taxon 0."""
    mass: dict[int, float] = {}
    for unitig_id, length in lengths.items():
        weights = resolved.get(unitig_id) or {}
        total = sum(value for value in weights.values() if value > 0)
        if total <= 0:
            mass[0] = mass.get(0, 0.0) + length
            continue
        for taxon, value in weights.items():
            if value > 0:
                mass[taxon] = mass.get(taxon, 0.0) + length * value / total
    grand = sum(mass.values())
    if grand <= 0:
        return {}
    return {taxon: mass[taxon] / grand for taxon in sorted(mass, key=lambda key: (-mass[key], key))}


def _write_assignments(
    path: Path, resolved: dict[str, dict[int, float]], lengths: dict[str, int], taxonomy: Taxonomy
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["unitig_id", "length", "taxon_id", "name", "rank", "probability", "distribution"])
        for unitig_id, length in lengths.items():
            weights = resolved.get(unitig_id) or {}
            taxon, probability = argmax_taxon(weights)
            distribution = ",".join(
                f"{key}:{weights[key]:.6g}" for key in sorted(weights, key=lambda key: (-weights[key], key))
            )
            writer.writerow(
                [unitig_id, length, taxon, taxonomy.name(taxon), taxonomy.rank(taxon), f"{probability:.6g}", distribution]
            )


def _write_profile(path: Path, profile: dict[int, float], taxonomy: Taxonomy, resolver: str) -> None:
    """Write the length-weighted profile. Each row records the resolver that produced it."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["taxon_id", "name", "rank", "fraction", "resolver"])
        for taxon, fraction in profile.items():
            writer.writerow([taxon, taxonomy.name(taxon), taxonomy.rank(taxon), f"{fraction:.6g}", resolver])


def _metametro_version() -> str:
    """Installed MetaMetro version, recorded on every row."""
    from importlib.metadata import version

    return version("metametro")


def _metametro_commit() -> str | None:
    """Commit of the installed MetaMetro, or None when it cannot be told.

    pip's ``direct_url.json`` gives the commit for a git install; for an
    editable install from a local checkout (the ``external/MetaMetro``
    submodule) the checkout's ``HEAD`` is read with git.
    """
    import json
    import subprocess
    from importlib.metadata import PackageNotFoundError, distribution
    from urllib.parse import unquote, urlparse

    try:
        text = distribution("metametro").read_text("direct_url.json")
    except PackageNotFoundError:
        return None
    if not text:
        return None
    info = json.loads(text)
    commit = (info.get("vcs_info") or {}).get("commit_id")
    if commit:
        return str(commit)
    url = urlparse(str(info.get("url", "")))
    if url.scheme != "file":
        return None
    try:
        found = subprocess.run(
            ["git", "-C", unquote(url.path), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    return found.stdout.strip() or None


def _canonical_identity(bench: str) -> str | None:
    """MetaMetro's expected identity of a default build of ``bench``; None when not pinned."""
    from metametro.bench import canonical_identity

    return canonical_identity(bench)


def _roll_profile_to_rank(
    resolved: dict[str, dict[int, float]],
    lengths: dict[str, int],
    taxonomy: Taxonomy,
    rank: str,
) -> dict[int, float]:
    """Length-weighted predicted profile rolled up to ``rank``; unmapped/unresolved mass is taxon 0."""
    mass: dict[int, float] = {}
    for unitig_id, length in lengths.items():
        weights = resolved.get(unitig_id) or {}
        total = sum(value for value in weights.values() if value > 0)
        if total <= 0:
            mass[0] = mass.get(0, 0.0) + length
            continue
        for taxon, value in weights.items():
            if value <= 0:
                continue
            rolled = taxonomy.ancestor_at_rank(taxon, rank) or 0
            mass[rolled] = mass.get(rolled, 0.0) + length * value / total
    grand = sum(mass.values())
    if grand <= 0:
        return {}
    return {taxon: mass[taxon] / grand for taxon in mass}


def _gold_length_profile(
    by_unitig: dict[str, set[int]],
    lengths: dict[str, int],
    taxonomy: Taxonomy,
    rank: str | None = None,
) -> dict[int, float]:
    """Length-weighted gold abundance profile over labelled unitigs."""
    mass: dict[int, float] = {}
    for unitig_id, labels in by_unitig.items():
        length = lengths.get(unitig_id, 0)
        if length <= 0:
            continue
        if rank is None:
            targets = sorted(labels)
        else:
            targets = sorted({taxonomy.ancestor_at_rank(label, rank) for label in labels} - {None})
        if not targets:
            continue
        share = length / len(targets)
        for taxon in targets:
            mass[taxon] = mass.get(taxon, 0.0) + share
    grand = sum(mass.values())
    if grand <= 0:
        return {}
    return {taxon: mass[taxon] / grand for taxon in mass}


def _gold_metrics(
    outdir: Path,
    graph,
    resolved: dict[str, dict[int, float]],
    taxonomy: Taxonomy,
    lengths: dict[str, int] | None = None,
    rank: str = DEFAULT_SOLVE_RANK,
) -> tuple[dict | None, str | None]:
    """Score resolved argmax taxa against gold taxon ids, or say why not.

    Gold is MetaMetro ``ground_truth/taxon_nodes.tsv``. A unitig's gold is the
    union over its CFA members. Gold values must be NCBI taxon ids; bench
    label names such as ``taxon_1`` are not mapped to taxa.     The primary score
    is at ``rank`` (species by default). Genus, species, lineage, and
    unresolved calls are also reported (``rank_metrics``); ``exact`` keeps
    the exact-taxid scores.
    """
    from metametro.bench import load_bench_gold
    from metametro.errors import ContractError

    try:
        gold = load_bench_gold(outdir, GOLD_NAMESPACE)
    except ContractError as exc:
        text = str(exc).lower()
        if any(marker in text for marker in ("gold.sha256", "gold_sha256", "canonical gold", "not the canonical")):
            return None, f"gold digest check failed: {exc}"
        return None, f"no gold {GOLD_NAMESPACE} labels on this bench: {exc}"
    # Judge the labels on this graph's nodes, not the declared vocabulary
    # (taxon_values.tsv), so one stale vocabulary entry cannot null the metrics.
    observed = {
        unitig.unitig_id: {value for member in unitig.members for value in gold.nodes.get(member, ())}
        for unitig in graph.unitigs
    }
    names = sorted({value for labels in observed.values() for value in labels if not value.isdigit()})
    if names:
        shown = ", ".join(names[:5])
        return None, (
            f"gold {GOLD_NAMESPACE} labels are bench names ({shown}), not NCBI taxon ids, "
            "and ground_truth has no mapping from them to taxon ids"
        )
    by_unitig = {unitig_id: {int(value) for value in labels} for unitig_id, labels in observed.items() if labels}
    if not by_unitig:
        return None, f"no unitig carries a gold {GOLD_NAMESPACE} label"
    gold_ids = {taxon for labels in by_unitig.values() for taxon in labels}
    unknown_gold = sorted(gold_ids - taxonomy.by_id.keys())
    if unknown_gold:
        shown = ", ".join(str(taxon) for taxon in unknown_gold[:10])
        return None, f"gold taxon ids are not in the loaded taxdump ({taxonomy.version}): {shown}"
    single = {unitig_id: next(iter(labels)) for unitig_id, labels in by_unitig.items() if len(labels) == 1}
    calls = {unitig_id: argmax_taxon(resolved.get(unitig_id) or {})[0] for unitig_id in by_unitig}
    hits = sum(1 for unitig_id, labels in by_unitig.items() if calls[unitig_id] in labels)
    scores = classification_scores(resolved, single) if single else {}
    unitig_lengths = (
        {u: lengths[u] for u in by_unitig if u in lengths}
        if lengths is not None
        else {u.unitig_id: len(u.sequence) for u in graph.unitigs if u.unitig_id in by_unitig}
    )
    gold_genus = _gold_length_profile(by_unitig, unitig_lengths, taxonomy, rank=PRIMARY_RANK)
    # Score predictions on exactly the unitigs that enter the gold genus profile,
    # so unitigs without a gold genus ancestor do not inflate the genus L1.
    genus_support = {
        unitig_id: length
        for unitig_id, length in unitig_lengths.items()
        if any(taxonomy.ancestor_at_rank(label, PRIMARY_RANK) is not None for label in by_unitig.get(unitig_id, ()))
    }
    pred_genus = _roll_profile_to_rank(resolved, genus_support, taxonomy, PRIMARY_RANK)
    gold_exact = _gold_length_profile(by_unitig, unitig_lengths, taxonomy, rank=None)
    pred_exact = _length_profile(resolved, unitig_lengths)
    exact_abundance = abundance_scores(pred_exact, gold_exact)
    if gold_genus:
        profile_genus: dict = {"profile_genus": abundance_scores(pred_genus, gold_genus)}
    else:
        profile_genus = {
            "profile_genus": None,
            "profile_genus_reason": "no gold taxon labels have a genus ancestor",
        }
    return {
        "gold_namespace": GOLD_NAMESPACE,
        "n_labelled_unitigs": len(by_unitig),
        "n_single_label_unitigs": len(single),
        **rank_metrics(calls, by_unitig, taxonomy, primary_rank=rank),
        **profile_genus,
        "exact": {
            "accuracy_any": hits / len(by_unitig),
            "accuracy": scores.get("accuracy"),
            "precision": scores.get("precision"),
            "recall": scores.get("recall"),
            "f1": scores.get("f1"),
            "l1": exact_abundance["l1"],
            "bray_curtis": exact_abundance["bray_curtis"],
            "jaccard": exact_abundance["jaccard"],
        },
    }, None


def _colour_distributions(graph, *, namespace: str = TAXONOMIC_NAMESPACE) -> dict[str, dict[int, float]]:
    """Normalized mass on the taxonomic colour ids (``kraken2`` or ``metax``) on each unitig.

    Uses ``graph.color_weights`` (from MetaMetro's weighted Kraken2 or Metax
    colouring, mapped through ``graph.mapping``) when present, and falls back
    to uniform mass when a unitig carries unweighted colours.
    """
    from .tocumg import node_colour_distributions

    return node_colour_distributions(graph, namespace=namespace)


def _phage_preflight(spec) -> list[str]:
    """Errors MetaMetro raises before it would assemble a phage bench. Empty when ready.

    These are the checks ``build(..., execute=True)`` runs before writing:
    the pinned genome FASTA files (``check_genomes``) and the programs on PATH.
    Other benches return an empty list.
    """
    if not spec.name.startswith(_PHAGE_PREFIX):
        return []
    from metametro.bench.data.universal.catalog import require_programs
    from metametro.bench.genomes import check_genomes
    from metametro.bench.paths import repo_root
    from metametro.errors import ContractError

    errors: list[str] = []
    try:
        check_genomes(spec.name, repo_root() / "data" / "raw" / "genomes")
    except ContractError as exc:
        errors.extend(exc.errors)
    try:
        require_programs(spec, _PHAGE_PROGRAMS)
    except ContractError as exc:
        errors.extend(exc.errors)
    return errors


def _merge_used(rows: Sequence[dict]) -> list[dict]:
    """Union of the per-bench ``colourings_used`` blocks, first occurrence wins."""
    merged: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for row in rows:
        for entry in row.get("colourings_used", []) or []:
            key = (str(entry.get("name")), str(entry.get("status")))
            if key not in seen:
                seen.add(key)
                merged.append(entry)
    return merged


def _is_empty_layer_error(exc: BaseException) -> bool:
    """MetaMetro refuses to filter on a colour namespace that has no rows."""
    text = str(exc)
    return "has no rows in the colour dictionary" in text
