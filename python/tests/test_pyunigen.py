import itertools
import random
from collections import Counter

import pytest
from pyunigen import Sampler

# var 7 is in no clause: Arjun takes it out of the CNF into the count's multiplier
CLAUSES = [[1, 2], [-1, 3], [-3, 4, 5], [-2, -5], [4, -6], [7, -7]]
NVARS = 7


def solutions(proj):
    sols = set()
    for bits in itertools.product([False, True], repeat=NVARS):
        if all(any(bits[abs(lit) - 1] == (lit > 0) for lit in cl) for cl in CLAUSES):
            sols.add(tuple(v if bits[v - 1] else -v for v in proj))
    return sols


def make_sampler(arjun):
    s = Sampler(seed=3, arjun=arjun)
    for cl in CLAUSES:
        s.add_clause(cl)
    return s


@pytest.mark.parametrize("arjun", [True, False])
@pytest.mark.parametrize("proj", [[1, 2, 3, 4], [1, 4, 6, 7]])
def test_samples_are_solutions(arjun, proj):
    cells, hashes, samples = make_sampler(arjun).sample(num=50, sampling_set=proj)
    sols = solutions(proj)
    assert len(samples) == 50
    assert all(tuple(s) in sols for s in samples)
    assert cells * 2**hashes == len(sols)


@pytest.mark.parametrize("arjun", [True, False])
def test_no_sampling_set(arjun):
    cells, hashes, samples = make_sampler(arjun).sample(num=20)
    sols = solutions(range(1, NVARS + 1))
    assert len(samples) == 20
    assert all(tuple(s) in sols for s in samples)
    assert cells * 2**hashes == len(sols)


@pytest.mark.parametrize("arjun", [True, False])
def test_unsat(arjun):
    s = Sampler(arjun=arjun)
    s.add_clause([1])
    s.add_clause([-1])
    assert s.sample(num=5) == (0, 0, [])


# Arjun takes the free sampling vars out into a multiplier, which must be part of the count:
# https://github.com/meelgroup/approxmc/issues/87
README_CLAUSES = [[1, 2, 3], [3, 20]]
XOR = [[1, 2, 3], [1, -2, -3], [-1, 2, -3], [-1, -2, 3]]


def run(clauses, proj=None, num=5, arjun=True, given=None, **kwargs):
    s = Sampler(arjun=arjun, **kwargs)
    for cl in clauses:
        s.add_clause(cl)
    args = {"num": num}
    if proj is not None:
        args["sampling_set"] = proj
    if given is not None:
        args["cell_hash_count"] = given
    cells, hashes, samples = s.sample(**args)
    return cells * 2**hashes, samples


def brute_force(clauses, nvars, proj):
    sols = set()
    for bits in itertools.product([False, True], repeat=nvars):
        if all(any(bits[abs(lit) - 1] == (lit > 0) for lit in cl) for cl in clauses):
            sols.add(tuple(v if bits[v - 1] else -v for v in proj))
    return sols


def check_uniform(samples, sols):
    expected = len(samples) / len(sols)
    cnt = Counter(map(tuple, samples))
    assert set(cnt) <= sols
    stat = sum((cnt[s] - expected) ** 2 / expected for s in sols)
    dof = len(sols) - 1
    assert stat <= dof + 8 * (2 * dof) ** 0.5 + 20


@pytest.mark.parametrize("arjun", [True, False])
@pytest.mark.parametrize("clauses, proj, exact", [
    (README_CLAUSES, range(1, 10), 7 * 2**6),
    (README_CLAUSES, [9, 3, 7, 1, 5, 2, 8, 4, 6], 7 * 2**6),
    (README_CLAUSES, None, 11 * 2**16),
    (README_CLAUSES, range(1, 21), 11 * 2**16),
    (README_CLAUSES, [1, 2, 3], 7),
    (README_CLAUSES, [], 1),
    ([[1, 20]], range(2, 10), 2**8),
    ([[1, 20]], [5], 2),
    ([[3, 20]], [3], 2),  # 20 can always satisfy the clause
    ([[-5]], None, 2**4),
    ([[1, -2], [-1, 2], [10, 9]], None, 2 * 2**6 * 3),
    (XOR + [[10, 9]], range(1, 9), 4 * 2**5),
    ([[1, 200]], None, 3 * 2**198),
    ([list(range(1, 16)), [40, 41]], range(1, 40), (2**15 - 1) * 2**24),
])
def test_count_with_free_vars(clauses, proj, exact, arjun):
    count, samples = run(clauses, proj, arjun=arjun)
    assert exact / 1.8 <= count <= exact * 1.8
    if exact <= 72 or (arjun and exact < 2**20):
        assert count == exact
    assert len(samples) == 5
    if proj is not None:
        assert all([abs(lit) for lit in s] == list(proj) for s in samples)


@pytest.mark.parametrize("arjun", [True, False])
def test_unsat_with_free_vars(arjun):
    assert run([[1], [-1], [2, 20]], arjun=arjun) == (0, [])
    assert run([[1], [-1], [2, 20]], range(1, 10), arjun=arjun) == (0, [])


@pytest.mark.parametrize("arjun", [True, False])
@pytest.mark.parametrize("seed", range(60))
def test_random_cnf(seed, arjun):
    rnd = random.Random(seed)
    nvars = rnd.randint(3, 10)
    used = rnd.sample(range(1, nvars), rnd.randint(2, nvars - 1)) + [nvars]
    clauses = [[nvars, rnd.choice((1, -1)) * rnd.choice(used[:-1])]]
    for _ in range(rnd.randint(0, 2 * len(used))):
        cl = rnd.sample(used, min(len(used), rnd.choice((1, 2, 3, 3, 4))))
        clauses.append([rnd.choice((1, -1)) * v for v in cl])
    proj = rnd.sample(range(1, nvars + 1), rnd.randint(1, nvars))
    sols = brute_force(clauses, nvars, proj)
    count, samples = run(clauses, proj, num=20 * len(sols) or 5, arjun=arjun, seed=seed)
    if not sols:
        assert (count, samples) == (0, [])
        return
    assert len(samples) == 20 * len(sols)
    assert len(sols) / 1.8 <= count <= len(sols) * 1.8
    if len(sols) <= 72:
        assert count == len(sols)
    check_uniform(samples, sols)


@pytest.mark.parametrize("arjun", [True, False])
def test_free_vars_are_sampled_uniformly(arjun):
    # 7 * 2**40 solutions: look at each free var, and at each solution of the rest
    num = 2000 if arjun else 200  # slow without Arjun
    proj = list(range(1, 44))
    count, samples = run([[1, 2, 3], [3, 50]], proj, num=num, arjun=arjun)
    assert 7 * 2**40 / 1.8 <= count <= 7 * 2**40 * 1.8
    assert len(set(map(tuple, samples))) == num
    for v in range(4, 44):
        assert abs(sum(s[v - 1] > 0 for s in samples) - num / 2) < 6 * (num / 4) ** 0.5
    check_uniform([s[:3] for s in samples], brute_force([[1, 2, 3]], 3, [1, 2, 3]))


@pytest.mark.parametrize("arjun", [True, False])
@pytest.mark.parametrize("given", [(7, 6), (448, 0), (14, 5), (300, 0), (3, 7)])
def test_given_count(given, arjun):
    count, samples = run(README_CLAUSES, range(1, 10), num=200, arjun=arjun, given=given)
    assert 448 / 3.6 <= count <= 448 * 1.8
    assert len(samples) == 200
    assert {tuple(s[:3]) for s in samples} <= brute_force([[1, 2, 3]], 3, [1, 2, 3])


@pytest.mark.parametrize("arjun", [True, False])
def test_given_count_below_multiplier_is_not_unsat(arjun):
    count, samples = run([[1, 20]], range(2, 10), arjun=arjun, given=(200, 0))
    assert count > 0
    assert len(samples) == 5


@pytest.mark.parametrize("arjun", [True, False])
def test_reinit_forgets_everything(arjun):
    s = Sampler(arjun=arjun)
    for cl in README_CLAUSES:
        s.add_clause(cl)
    s.sample(num=2, sampling_set=range(1, 10))
    s.__init__(arjun=arjun)
    s.add_clause([1, 2])
    cells, hashes, samples = s.sample(num=5)
    assert cells * 2**hashes == 3
    assert all([abs(lit) for lit in x] == [1, 2] for x in samples)


@pytest.mark.parametrize("kwargs, error", [
    ({"epsilon": 3}, ValueError),
    ({"epsilon": 0}, ValueError),
    ({"delta": 1}, ValueError),
    ({"kappa": -0.5}, ValueError),
    ({"verbosity": -1}, ValueError),
    ({"seed": "x"}, TypeError),
    ({"nosuchoption": 1}, TypeError),
])
def test_bad_sampler_args(kwargs, error):
    with pytest.raises(error):
        Sampler(**kwargs)
