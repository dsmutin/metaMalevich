"""Boundary checks for the one-step genus vote."""

import pytest

from metamalevich.hybrid import hybrid_vote

pytestmark = pytest.mark.mandatory


def test_voting(tmp_path):
    """Preserve ties and unresolved ancestry, and forbid cascading updates."""
    v = {"a": {10: .68, 11: .32}, "b": {11: 1.}, "c": {12: 1.}, "d": {},
         "e": {}, "f": {10: .5, 11: .5}, "g": {13: 1.}, "h": {12: .679, 10: .321}}
    lens = dict.fromkeys(v, 10)
    lens.update(c=19, g=100, h=100)
    tree = tmp_path / "nodes.dmp"
    tree.write_text("1|1|no rank|\n2|1|genus|\n3|1|genus|\n10|2|species|\n11|2|species|\n"
                    "12|3|species|\n13|14|species|\n14|13|genus|\n")
    tsv = tmp_path / "sim.tsv"
    lines = ["source\ttarget\tweight"]
    for i, j in ["ad", "bd", "cd", "de", "cf", "gd", "hd", "ce"]:
        w = .179 if j == "e" and i == "c" else .18
        lines += [f"{i}\t{j}\t{w}", f"{j}\t{i}\t{w}"]
    tsv.write_text("\n".join(lines))
    assert hybrid_vote(v, lens, tsv, tree) == {**v, "d": {10: 1.}}
    assert not v["d"]


@pytest.mark.parametrize("record", [
    "a b nan", "a b inf", "a b 1.1", "a b -0.1", "a a 1", "a x 1", "b a 1",
    "a b 0.5", "a b", "a b 1 extra", "",
])
def test_bad_similarity(record, tmp_path):
    """Reject unknown, asymmetric, duplicate, malformed and non-finite rows."""
    path = tmp_path / "sim.tsv"
    path.write_text("source\ttarget\tweight\nb\ta\t1\n" + record.replace(" ", "\t"))
    with pytest.raises(ValueError):
        hybrid_vote({"a": {}, "b": {}}, {"a": 1, "b": 1}, path, tmp_path)


def test_fill_only_never_overwrites_weak_mixtures(tmp_path):
    """Distinguish an empty distribution from genuine multi-colour support."""
    edges = tmp_path / "pairs.tsv"
    edges.write_text("source\ttarget\tweight\na\tb\t1\nb\ta\t1\na\tc\t1\nc\ta\t1\n")
    (tmp_path / "nodes.dmp").write_text("1|1|no rank|\n2|1|genus|\n3|2|species|\n")
    v = {"a": {3: 1.}, "b": {4: .4, 5: .3, 6: .3}, "c": {}}
    lens = dict.fromkeys(v, 100)
    assert hybrid_vote(v, lens, edges, tmp_path)["b"] == {3: 1.}
    assert hybrid_vote(v, lens, edges, tmp_path, fill_only=True) == {**v, "c": {3: 1.}}
