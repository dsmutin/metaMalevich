"""Colour an existing community assembly with MetaMetro and score origin-genome gold.

The assembly graph is the MEGAHIT FASTG already written under the community
work directory. Colourings are MetaMetro layers. Gold taxon ids come from the
simulated genomes named in the accession pin, not from a classifier and not
from a minimap2 contig alignment.
"""

from __future__ import annotations

import csv
import importlib.util
import os
from pathlib import Path

from metamalevich.colourings_used import describe_colourings, load_bench_manifest
from metamalevich.solve import RESOLVER, SOLVE_COLOURINGS, _is_empty_layer_error, _resolve_built
from metamalevich.taxonomy import Taxonomy, parse_taxdump

# Community contigs are short, so origin membership uses 21-mers rather than
# the MEGAHIT assembly k. shortcut: k=21 majority, raise k when contigs are long enough
ORIGIN_K = 21
COMMUNITY_COLOURINGS = (*SOLVE_COLOURINGS, "coverage", "entropy")
_RANK_NAMES = {
    "S": "species",
    "G": "genus",
    "F": "family",
    "species": "species",
    "genus": "genus",
    "family": "family",
}


class SamovarTaxonomy:
    """TAXDUMP names and membership, with rank walks from Samovar."""

    def __init__(self, dump: Taxonomy, parser) -> None:
        self._dump = dump
        self._parser = parser
        self.by_id = dump.by_id
        self.version = dump.version
        self.source = "samovar"

    def ancestor_at_rank(self, taxon_id: int, rank: str) -> int | None:
        """Return the Samovar ancestor at ``rank``, or None when that rank is absent."""
        if taxon_id == 0:
            return None
        target = _RANK_NAMES.get(rank, rank)
        found = self._parser.get_ancestor_by_rank(int(taxon_id), target)
        return None if found is None else int(found)

    def ancestors(self, taxon_id: int) -> list[int]:
        return self._dump.ancestors(taxon_id)

    def name(self, taxon_id: int) -> str:
        return self._dump.name(taxon_id)

    def rank(self, taxon_id: int) -> str:
        return self._dump.rank(taxon_id)


def _nodes_dmp(raw: str) -> Path:
    path = Path(raw)
    if path.is_dir():
        path = path / "nodes.dmp"
    names = path.parent / "names.dmp"
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty nodes.dmp: {path}")
    if not names.is_file() or names.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty names.dmp: {names}")
    return path


def _taxonomy_engine(raw: str) -> Path:
    root = Path(raw)
    for path in (
        root / "samovar" / "taxonomy_engine.py",
        root / "src" / "samovar" / "taxonomy_engine.py",
        root / "taxonomy_engine.py",
    ):
        if path.is_file() and path.stat().st_size > 0:
            return path
    raise FileNotFoundError(f"taxonomy_engine.py was not found under SAMOVAR_SRC={root}")


def load_example_taxonomy() -> SamovarTaxonomy:
    """Load the example TAXDUMP and Samovar rank walker. Stop if either is unset."""
    taxdump = os.environ.get("TAXDUMP", "").strip()
    samovar_src = os.environ.get("SAMOVAR_SRC", "").strip()
    if not taxdump:
        raise ValueError(
            "TAXDUMP is unset. Point it at nodes.dmp or the directory that contains nodes.dmp and names.dmp."
        )
    if not samovar_src:
        raise ValueError(
            "SAMOVAR_SRC is unset. Point it at the Samovar checkout that contains taxonomy_engine.py."
        )
    nodes = _nodes_dmp(taxdump)
    engine = _taxonomy_engine(samovar_src)
    spec = importlib.util.spec_from_file_location("taxonomy_engine", engine)
    if spec is None or spec.loader is None:
        raise ValueError(f"could not load {engine}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    parser = module.NCBITaxonomyParser(str(nodes))
    dump = parse_taxdump(nodes.parent)
    return SamovarTaxonomy(dump, parser)


def _require_file(path: Path, label: str) -> Path:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty {label}: {path}")
    return path


def _require_dir(path: Path, label: str) -> Path:
    if not path.is_dir():
        raise FileNotFoundError(f"missing {label}: {path}")
    return path


def assembly_k(work: Path) -> int:
    """Highest MEGAHIT ``k<int>.contigs.fa`` under ``work/megahit``."""
    from metametro.bench.data.universal.community import highest_megahit_contigs

    folder = work / "megahit" / "intermediate_contigs"
    if not folder.is_dir():
        raise FileNotFoundError(f"missing MEGAHIT intermediate contigs: {folder}")
    chosen = highest_megahit_contigs([path.name for path in folder.iterdir()])
    if chosen is None:
        raise FileNotFoundError(f"{folder} has no k<int>.contigs.fa")
    return int(Path(chosen).name.split(".", 1)[0][1:])


def accession_taxa(path: Path) -> dict[str, int]:
    """Map a simulated accession, with or without version, to its pin taxid."""
    _require_file(path, "accession pin")
    mapping: dict[str, int] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"{path}: accession pin contains no rows")
    for row in rows:
        if str(row.get("role") or "").strip() != "sim":
            continue
        accession = str(row.get("accession") or "").strip()
        raw_tax = str(row.get("tax_id") or "").strip()
        if not accession or not raw_tax:
            raise ValueError(f"{path}: sim row needs accession and tax_id")
        taxon_id = int(raw_tax)
        mapping[accession] = taxon_id
        mapping[accession.split(".", 1)[0]] = taxon_id
    if not mapping:
        raise ValueError(f"{path}: accession pin has no sim rows")
    return mapping


def remap_kraken_ids(source: Path, destination: Path, cfa_ids: set[str]) -> Path:
    """Write Kraken2 output whose sequence ids are CFA node ids.

    Example contig Kraken files use MEGAHIT names ``NODE_*_ID_<n>``. MetaMetro
    ``fastg_to_cfa`` stores the same contig as ``n<n:06d>``.
    """
    _require_file(source, "Kraken2 contig output")
    destination.parent.mkdir(parents=True, exist_ok=True)
    matched = 0
    with source.open(encoding="utf-8", errors="replace") as inn, destination.open("w", encoding="utf-8") as out:
        for line in inn:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                raise ValueError(f"{source}: Kraken2 line has fewer than 3 columns")
            seq_id = parts[1]
            if seq_id not in cfa_ids and "_ID_" in seq_id:
                ident = seq_id.rsplit("_ID_", 1)[-1]
                if ident.isdigit():
                    seq_id = f"n{int(ident):06d}"
            if seq_id in cfa_ids:
                matched += 1
            parts[1] = seq_id
            out.write("\t".join(parts) + "\n")
    if matched == 0:
        raise ValueError(f"{source}: no sequence id matches a CFA node id")
    return destination


def write_origin_gold(
    outdir: Path,
    graph,
    genomes: dict[str, str],
    acc_to_tax: dict[str, int],
    *,
    k: int = ORIGIN_K,
) -> int:
    """Write scorer-only gold from k-mer membership in the simulated genomes.

    A node is labelled when one genome holds more than half of its k-mer
    positions. The taxid is the accession-pin taxid of that genome. Gold is
    written under ``ground_truth/`` after colouring, so it is not a graph colour.
    """
    from metametro.bench.ground_truth import GoldLabels, write_gold, write_gold_digest
    from metametro.bench.phage_gold import node_membership
    from metametro.formats.cfa.io import load_cfa
    from metametro.tables import read_yaml, write_yaml

    membership = node_membership(graph.sequences, genomes, k)
    node_labels: dict[str, tuple[str, ...]] = {}
    labelled = 0
    for node_id in graph.sequences:
        owner = membership.owner(node_id)
        taxon = None
        if owner:
            key = owner.split("|", 1)[0]
            taxon = acc_to_tax.get(owner) or acc_to_tax.get(key) or acc_to_tax.get(key.split(".", 1)[0])
        if taxon is None:
            node_labels[node_id] = ()
            continue
        node_labels[node_id] = (str(taxon),)
        labelled += 1
    if labelled == 0:
        raise ValueError("no contig has a majority k-mer match to a simulated genome")
    edge_labels: dict[str, tuple[str, ...]] = {}
    for row in graph.edges:
        left = node_labels.get(row["source"], ())
        right = node_labels.get(row["target"], ())
        edge_labels[row["edge_id"]] = left if left and left == right else ()
    values = tuple(sorted({value for labels in node_labels.values() for value in labels}, key=int))
    cfa = load_cfa(outdir / "cfa")
    write_gold(
        outdir,
        {
            "taxon": GoldLabels(
                namespace="taxon",
                values=values,
                nodes=node_labels,
                edges=edge_labels,
            )
        },
        cfa,
    )
    digest = write_gold_digest(outdir)
    manifest_path = outdir / "manifest.yaml"
    manifest = read_yaml(manifest_path)
    manifest["gold_sha256"] = digest
    write_yaml(manifest_path, manifest)
    return labelled


def solve_community_work(
    work: Path,
    destination: Path,
    *,
    accessions: Path,
    colourings: tuple[str, ...] | None = None,
    resolver: str = RESOLVER,
    rank: str = "species",
    kraken_output: Path | None = None,
    kaiju_output: Path | None = None,
) -> dict:
    """Colour one existing community FASTG with MetaMetro and score origin gold."""
    from metametro.bench.colourings import BuildContext
    from metametro.bench.materialize import materialize
    from metametro.contracts.assembly import fastg_to_cfa, load_genomes

    work = _require_dir(Path(work), "community work directory")
    fastg = _require_file(work / "megahit" / "assembly.fastg", "MEGAHIT FASTG")
    sim = _require_dir(work / "sim", "simulated genome directory")
    kraken_source = Path(kraken_output) if kraken_output is not None else work / "reprofile" / "contigs.kraken"
    _require_file(kraken_source, "Kraken2 contig output")
    taxonomy = load_example_taxonomy()
    acc_to_tax = accession_taxa(Path(accessions))
    genomes = load_genomes(sim)
    destination = Path(destination)
    if destination.exists() and any(destination.iterdir()):
        raise ValueError(f"output directory is not empty: {destination}")
    destination.mkdir(parents=True, exist_ok=True)
    k = assembly_k(work)
    graph = fastg_to_cfa(fastg, k=k, graph_id=work.name)
    cfa_ids = {row["node_id"] for row in graph.nodes}
    remapped = destination / "contigs.cfa.kraken"
    remap_kraken_ids(kraken_source, remapped, cfa_ids)
    layers = tuple(colourings or COMMUNITY_COLOURINGS)
    if "kraken2" not in layers:
        raise ValueError("community solve requires the taxonomic colouring kraken2")
    kaiju_path = Path(kaiju_output) if kaiju_output is not None else work / "reprofile" / "contigs.kaiju"
    ctx = BuildContext(
        selected=layers,
        work_dir=destination / "work",
        kraken_output=remapped,
        kaiju_output=kaiju_path if kaiju_path.is_file() else None,
        kaiju_db=work / "kaiju_db" if (work / "kaiju_db").is_dir() else None,
    )
    made = materialize(graph, destination, ctx, gold_namespaces=("taxon",))
    origin_k = min(ORIGIN_K, k)
    labelled = write_origin_gold(destination, graph, genomes, acc_to_tax, k=origin_k)
    applied = [layer for layer in layers if layer in set(made.colourings)]
    skipped = [layer for layer in layers if layer not in set(made.colourings)]
    row = {
        "bench": work.name,
        "build_status": "built",
        "colourings": list(made.colourings),
        "n_origin_labelled": labelled,
        "origin_k": origin_k,
        "gold_source": "simulated_genome_kmers",
    }
    try:
        row.update(
            _resolve_built(
                destination,
                applied,
                taxonomy,
                resolver,
                destination / "solve",
                rank,
                colourings_used=list(made.colourings),
                colourings_requested=list(layers),
            )
        )
    except (ValueError, OSError, RuntimeError) as exc:
        if not _is_empty_layer_error(exc):
            raise
        from metametro.bench import load_bench_cdbg

        try:
            full_colors = load_bench_cdbg(destination).colors
        except Exception:
            full_colors = None
        row.update(
            {
                "build_status": "error",
                "solved": False,
                "error": f"{work.name}: {exc}",
                "colourings_used": describe_colourings(
                    list(made.colourings),
                    requested=list(layers),
                    colors=full_colors,
                    manifest=load_bench_manifest(destination),
                ),
            }
        )
    if skipped:
        row["colourings_skipped"] = skipped
        row["colourings_skipped_reason"] = (
            f"MetaMetro did not apply {', '.join(skipped)} on this community graph"
        )
    ok = bool(row.get("solved")) and not skipped
    return {
        "status": "ok" if ok else "incomplete",
        "ok": ok,
        "resolver": resolver,
        "rank": rank,
        "taxonomic_layer": "kraken2",
        "colourings": list(layers),
        "colourings_used": list(row.get("colourings_used", [])),
        "benches": [row],
        "taxdump": taxonomy.version,
    }
