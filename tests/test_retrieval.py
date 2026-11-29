"""D6': retrieval metrics.

The claim worth pinning hardest: a constant scorer must land on the random
expectation. K59 established that a constant predictor is hard to beat on this
data, so if ties were resolved optimistically a model that learnt nothing
would come out with rank 1 on every query and a perfect Recall@1%.
"""

from __future__ import annotations

import numpy as np
import pytest

from dti.retrieval import (
    hold_out_positives,
    mean_rank,
    ndcg_at_k,
    novelty_bucket,
    random_expectation,
    recall_at_percent,
    reciprocal_rank,
    summarise,
)


# --------------------------------------------------------------------------
# Ranking
# --------------------------------------------------------------------------


def test_rank_is_one_based_and_counts_only_higher_scores():
    scores = np.array([0.1, 0.9, 0.5])
    assert mean_rank(scores, 1) == 1.0        # the highest
    assert mean_rank(scores, 2) == 2.0
    assert mean_rank(scores, 0) == 3.0


def test_a_constant_scorer_lands_on_the_random_expectation():
    """Not rank 1, and not rank N. This is the test the tie rule exists for."""
    for n in (2, 10, 565):
        scores = np.full(n, 4.2)
        assert mean_rank(scores, 0) == pytest.approx((n + 1) / 2)


def test_ties_share_the_mean_of_the_ranks_they_span():
    scores = np.array([5.0, 3.0, 3.0, 1.0])
    # Ranks 2 and 3 are tied, so both report 2.5.
    assert mean_rank(scores, 1) == pytest.approx(2.5)
    assert mean_rank(scores, 2) == pytest.approx(2.5)
    assert mean_rank(scores, 0) == 1.0
    assert mean_rank(scores, 3) == 4.0


# --------------------------------------------------------------------------
# Metrics
# --------------------------------------------------------------------------


def test_recall_cut_is_per_query_and_rounded_up():
    """A 560-target pool at 1% is the top 6, and a tiny pool is still the
    top 1 rather than the top 0."""
    ranks = np.array([6.0, 7.0, 1.0])
    pools = np.array([560.0, 560.0, 10.0])
    assert recall_at_percent(ranks, pools, 1.0) == pytest.approx(2 / 3)


def test_recall_never_cuts_at_zero():
    assert recall_at_percent(np.array([1.0]), np.array([5.0]), 1.0) == 1.0


def test_reciprocal_rank_rewards_the_top():
    assert reciprocal_rank(np.array([1.0, 2.0])) == pytest.approx(0.75)


def test_ndcg_is_zero_beyond_the_cut():
    assert ndcg_at_k(np.array([21.0]), 20) == 0.0
    assert ndcg_at_k(np.array([1.0]), 20) == pytest.approx(1.0)


def test_ndcg_decays_with_rank():
    assert ndcg_at_k(np.array([1.0])) > ndcg_at_k(np.array([5.0])) > 0.0


def test_summarise_on_no_queries_is_nan_not_a_crash():
    """A novelty bucket can be empty; the report says so rather than failing."""
    metrics = summarise(np.array([]), np.array([]))
    assert metrics.n_queries == 0
    assert np.isnan(metrics.mrr)


def test_the_random_expectation_is_not_one_percent_exactly():
    """Quoting "1%" would be wrong: the per-query cut is rounded up, and a
    random MRR is the harmonic number over the pool, not 1/N."""
    expected = random_expectation(np.array([560.0] * 4))
    assert expected.recall_at_1pct == pytest.approx(6 / 560)
    assert expected.mrr > 1 / 560          # harmonic, far above 1/N
    assert expected.mrr < 0.02


def test_a_constant_model_matches_the_random_expectation_end_to_end():
    """The two tests above, joined: scoring every target identically must
    reproduce what a random ranking would score."""
    pools = np.array([101.0] * 50)
    ranks = np.array([mean_rank(np.zeros(101), 0)] * 50)
    constant = summarise(ranks, pools)
    expected = random_expectation(pools)
    assert constant.median_rank == pytest.approx(expected.median_rank)
    assert constant.recall_at_1pct == 0.0       # rank 51 is not in the top 2
    assert expected.recall_at_1pct == pytest.approx(2 / 101)


# --------------------------------------------------------------------------
# Holding positives out
# --------------------------------------------------------------------------


def test_every_drug_keeps_at_least_one_target_in_training():
    """Otherwise the query measures cold start, not retrieval."""
    drug = np.repeat(np.arange(20), 3)
    held = hold_out_positives(drug, 0.9, seed=0)
    remaining = np.setdiff1d(np.arange(60), held)
    assert set(drug[remaining].tolist()) == set(range(20))


def test_a_drug_with_a_single_target_is_never_drawn_from():
    drug = np.array([0, 1, 1])
    held = hold_out_positives(drug, 0.5, seed=0)
    assert 0 not in held


def test_holding_out_is_reproducible_for_a_seed():
    drug = np.repeat(np.arange(10), 4)
    first = hold_out_positives(drug, 0.25, seed=3)
    second = hold_out_positives(drug, 0.25, seed=3)
    assert first.tolist() == second.tolist()


def test_different_seeds_hold_out_different_positives():
    drug = np.repeat(np.arange(30), 4)
    first = hold_out_positives(drug, 0.25, seed=1)
    second = hold_out_positives(drug, 0.25, seed=2)
    assert first.tolist() != second.tolist()


# --------------------------------------------------------------------------
# Novelty buckets
# --------------------------------------------------------------------------


def test_novelty_buckets_use_the_projects_own_cutoff():
    edges = (0.4, 0.7)
    assert "tanıdık" in novelty_bucket(0.95, edges)
    assert "ilişkili" in novelty_bucket(0.55, edges)
    assert "yeni" in novelty_bucket(0.2, edges)


def test_bucket_edges_are_inclusive_below():
    edges = (0.4, 0.7)
    assert "tanıdık" in novelty_bucket(0.7, edges)
    assert "ilişkili" in novelty_bucket(0.4, edges)
