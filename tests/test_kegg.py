"""Tests for the KEGG module definition parser and completeness scoring.

Grammar tests: a space is AND, a comma is OR, a plus is a complex, a minus is non-essential, and a
leading minus marks a whole step non-essential. A comma is looser than a space inside parentheses
and tighter at the top level.

Snapshot tests pin facts about the vendored module table (for example, how many modules have one
top-level step, or that M00851 is a flat OR of 21 KOs). `pathways` reports per-module flags based
on these, so a new snapshot that changes them must be reviewed. See
src/metawrap2/data/kegg/SNAPSHOT.md.
"""

from __future__ import annotations

import pytest

from metawrap2 import kegg

# ── grammar ──────────────────────────────────────────────────────────────────────────────────


def test_a_comma_binds_tighter_than_a_space():
    """``K1 K2,K3`` parses as "K1, then either K2 or K3".

    The other reading, "either K1 and K2, or K3", would make a genome with only K3 look complete.
    """
    tree = kegg.parse_definition("K00001 K00002,K00003")
    assert len(kegg.top_level_steps(tree)) == 2
    routes = sorted(kegg._required_sets(tree), key=sorted)
    assert routes == [frozenset({"K00001", "K00002"}), frozenset({"K00001", "K00003"})]

    # ``K11023 -K11024 K11025``: a leading minus marks a whole step non-essential. Seven modules
    # use this form; parsing the minus as a binary operator rejects them.
    tree = kegg.parse_definition("K11023 -K11024 K11025")
    assert len(kegg.top_level_steps(tree)) == 3
    assert kegg._required_sets(tree) == [frozenset({"K11023", "K11025"})]


def test_inside_parentheses_a_comma_is_looser_than_a_space():
    """``(K1 K2,K3)`` is "K1 and K2, or K3"; at the top level ``K1 K2,K3`` stays two steps."""
    tree = kegg.parse_definition("(K00001 K00002,K00003)")
    assert len(kegg.top_level_steps(tree)) == 1
    routes = sorted(kegg._required_sets(tree), key=sorted)
    assert routes == [frozenset({"K00001", "K00002"}), frozenset({"K00003"})]

    tree = kegg.parse_definition("(K00003,K00001 K00002) K00004")
    assert len(kegg.top_level_steps(tree)) == 2
    routes = sorted(kegg._required_sets(tree), key=sorted)
    assert routes == [
        frozenset({"K00001", "K00002", "K00004"}),
        frozenset({"K00003", "K00004"}),
    ]


@pytest.mark.parametrize(
    "module, present",
    [
        # ARG5,6 (K12659) covers both the kinase and the reductase step.
        ("M00028", {"K00618", "K12659", "K00818", "K01438"}),
        # UMP synthase (K13421) covers orotate phosphoribosyltransferase and OMP decarboxylase.
        ("M00051", {"K11540", "K00226", "K13421"}),
    ],
)
def test_a_bifunctional_enzyme_alone_completes_its_steps(modules, module, present):
    score = kegg.score_module(modules[module], present)
    assert score.completeness_pathwise == 1.0
    assert score.completeness_stepwise == 1.0


def test_top_level_blocks_split_at_spaces_before_commas(modules):
    """M00854 needs the branching enzyme (K00700 or K16149) on both of its routes.

    KEGG splits a definition into blocks at top-level spaces, so the comma between the two
    routes binds inside the first block.
    """
    tree = modules["M00854"].tree
    assert len(kegg.top_level_steps(tree)) == 2
    assert all({"K00700", "K16149"} & route for route in kegg._required_sets(tree))


# ── scoring ──────────────────────────────────────────────────────────────────────────────────


def _module(definition: str, module_class: str = "Pathway modules; test") -> kegg.Module:
    return kegg.Module(
        module="M99999",
        name="test",
        module_class=module_class,
        definition=definition,
        tree=kegg.parse_definition(definition),
    )


def test_a_half_assembled_complex_is_a_missing_step_not_a_partial_one():
    """A complex with two of three subunits scores 2/3 pathwise and 0 stepwise.

    The complex is absent, which only the stepwise score shows; both scores are reported.
    """
    module = _module("K00001+K00002+K00003")
    score = kegg.score_module(module, {"K00001", "K00002"})
    assert score.completeness_pathwise == pytest.approx(2 / 3)
    assert score.completeness_stepwise == 0.0


# ── the vendored snapshot ────────────────────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def modules():
    return kegg.load_modules()


def test_every_definition_in_the_snapshot_parses(modules):
    """All 573 snapshot definitions parse; an unparsed module would score 0 for every genome."""
    assert len(modules) == 573


def test_a_definition_node_is_one_of_the_five_node_types():
    """`Node` is the real union, so every isinstance dispatch over it is checked.

    It was `Node = object` with the union only in a comment, which let `all_kos` read
    `node.children` off whatever it was given behind a type: ignore.
    """
    tree = kegg.parse_definition("K00844 (K01810,K06830) -K12345")
    assert isinstance(tree, kegg.Seq)
    assert kegg.all_kos(tree) == {"K00844", "K01810", "K06830", "K12345"}

    # Anything that is not a node is refused, as _required_sets already did.
    with pytest.raises(TypeError):
        kegg.all_kos("K00844")


def test_a_truncated_enumeration_still_requires_every_later_step(monkeypatch):
    """At MAX_PATHS the routes kept must still carry the steps after the cap.

    Six 10-way OR steps then K99999, with only the first KO of each OR present: 2.1.11 returned
    the partial product at the cap, so routes lacked K99999 and the module scored pathwise 1.0.
    """
    monkeypatch.setattr(kegg, "MAX_PATHS", 1000)
    steps = [
        "(" + ",".join("K%05d" % (10 * step + alt + 1) for alt in range(10)) + ")"
        for step in range(6)
    ]
    definition = " ".join(steps + ["K99999"])
    module = kegg.Module(
        "M99999", "test", "Pathway modules", definition, kegg.parse_definition(definition)
    )
    present = {"K%05d" % (10 * step + 1) for step in range(6)}

    routes = kegg._required_sets(module.tree)
    assert all("K99999" in route for route in routes)

    score = kegg.score_module(module, present)
    assert score.paths_truncated
    assert score.route_size == 7
    assert score.completeness_pathwise == pytest.approx(6 / 7)
