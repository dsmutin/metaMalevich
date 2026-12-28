"""Inference must use only requested classifier layers from MetaMetro."""

import json

import pytest
from metametro.bench.build import build
from metametro.contracts.classifiers import colour_from_kaiju_file, colour_from_kraken2_file_weighted
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cdbg.io import dump_cdbg
from metametro.formats.cfa.io import load_cfa

from metamalevich.cli import main
from metamalevich.predict import predict

pytestmark = pytest.mark.mandatory


@pytest.fixture
def ready(tmp_path):
    """Use MetaMetro to prepare two discordant classifier layers on a test bench."""
    root = build("bubble_strain_2", outdir=tmp_path / "bench").outdir
    cfa = load_cfa(root / "cfa")
    a, b = (cfa.edges[0][key] for key in ("source", "target"))
    kraken = tmp_path / "calls.kraken"
    kraken.write_text(
        f"C\t{a}\t562\t{len(cfa.sequences[a])}\t562:80 573:20\n"
        f"C\t{b}\t573\t{len(cfa.sequences[b])}\t562:30 573:70\n"
    )
    kaiju = tmp_path / "calls.kaiju"
    kaiju.write_text(f"C\t{a}\t573\n")
    coloured = colour_from_kraken2_file_weighted(cfa, kraken, operation="replace")
    graph = cfa_to_cdbg(colour_from_kaiju_file(coloured, kaiju))
    dump_cdbg(graph, root / "cdbg")
    ids = {m.cfa_node_id: m.unitig_id for m in graph.mapping}
    return root, ids[a], ids[b]


def test_prediction_without_gold_or_build(ready, tmp_path):
    """Weights, abstention and unclassified mass survive a CLI round trip."""
    root, a, b = ready
    before = predict(root, ["kaiju", "kraken2"], "probability_sum")
    assert before["assignments"][a] == pytest.approx({562: .4, 573: .6})
    assert before["assignments"][b] == pytest.approx({562: .3, 573: .7})
    assert before["profile_fractions"][0] > 0
    assert sum(before["profile_fractions"].values()) == pytest.approx(1)
    (root / "ground_truth").rename(tmp_path / "held_out")
    assert before == predict(root, ["kraken2", "kaiju"], "probability_sum")
    out = tmp_path / "profile.json"
    assert main(["predict", "--metametro-bench", str(root), "--colouring", "kraken2",
                 "--colouring", "kaiju", "--resolver", "probability_sum", "-o", str(out)]) == 0
    assert json.loads(out.read_text()) == json.loads(json.dumps(before))


def test_real_edge_layer(ready):
    """A Bayesian step consumes the link palette and can change the posterior."""
    root, a, _ = ready
    result = predict(root, ["kraken2"], "bayesian_edge")
    assert result["edge_colours_used"]
    assert result["colourings"]["kraken2"]["links"] > 0
    assert result["assignments"][a] != pytest.approx({562: .8, 573: .2})
    assert sum(result["profile_fractions"].values()) == pytest.approx(1)


def test_invalid_layers(ready):
    """Reject gold, duplicate source votes and unavailable classifier layers."""
    root, _, _ = ready
    for layers in ([], ["taxon"], ["ground_truth"], ["kraken2", "kraken2"], ["metax"]):
        with pytest.raises((ValueError, ContractError)):
            predict(root, layers)
    assert main(["predict", "--metametro-bench", str(root), "--colouring", "metax"]) == 1
    with pytest.raises(SystemExit):
        main(["predict", "--bench", "bubble_strain_2"])


def test_hybrid_cli(ready, tmp_path):
    """The CLI fills an empty node without opening benchmark truth."""
    root, a, b = ready
    (root / "ground_truth").rename(tmp_path / "hidden")
    v = predict(root, ["kraken2"], "probability_sum")["assignments"]
    c = next(i for i in v if not v[i])
    tsv = tmp_path / "knn.tsv"
    tsv.write_text(f"source\ttarget\tweight\n{a}\t{c}\t0.18\n{c}\t{a}\t0.18\n")
    (tmp_path / "nodes.dmp").write_text("1|1|no rank|\n561|1|genus|\n562|561|species|\n")
    out = tmp_path / "hybrid.json"
    args = ["predict", "--metametro-bench", str(root), "--colouring", "kraken2",
            "--resolver", "hybrid", "--taxdump", str(tmp_path), "-o", str(out)]
    assert main(args) == 1
    assert main([*args, "--similarities", str(tsv)]) == 0
    calls = json.loads(out.read_text())["assignments"]
    assert calls[c] == {"562": 1.0}
    assert calls[b] == pytest.approx({"562": .3, "573": .7})
    args[args.index("hybrid")] = "hybrid_fill"
    assert main([*args, "--similarities", str(tsv)]) == 0
    assert json.loads(out.read_text())["assignments"] == calls
