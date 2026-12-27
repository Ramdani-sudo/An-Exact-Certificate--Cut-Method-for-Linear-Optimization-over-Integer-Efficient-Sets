[Repository home](../README.md) · [Reproduction guide](reproduction.md)

# Optimizing over integer efficient decisions

A portfolio can pay high dividends and still be dominated by another portfolio with more wealth and a lower liquidity burden. The study first requires efficiency with respect to wealth and liquidity. Historical dividends then rank the efficient portfolios.

## The problem

Let $X = \lbrace x \in \mathbb{Z}_{\ge 0}^{n} : Ax \le b\rbrace$ be nonempty and bounded. The matrix $C$ defines the criteria, all written in maximization form. The vector $d$ defines a separate linear preference.

A feasible decision $x$ is **efficient** if no feasible $y$ satisfies $Cy \ge Cx$ componentwise with a strict improvement in at least one criterion. Denoting the set of efficient decisions by $E$, the problem is

$$
v^\star = \max_{x\in E} d^\top x .
$$

Two decisions can have the same criterion vector and different preference values. Discarding a criterion vector too early can therefore eliminate the best decision.

## How ECCM works

The **Exact Certificate–Cut Method** (ECCM) searches for an efficient decision with the highest preference. Sections 3 and 4 of the manuscript give the proofs and Algorithm 1.

1. **Solve the master problem.** Maximize the preference over the remaining candidates. The master retains every efficient decision that could improve the best known efficient value. Its optimum gives an upper bound.
2. **Project the candidate.** For a candidate $x$, maximize the sum of the criteria over $y \in X$ with $Cy \ge Cx$. Break ties by maximizing the preference. Any decision dominating $y$ would have a larger sum, so $y$ is efficient. Its preference updates the lower bound.
3. **Find a certificate if the bounds still differ.** Look for an integer move $g$ such that $x+g$ is feasible, $Cg \ge 0$ and $Cg \ne 0$. ECCM tests short moves and a primitive direction first. If necessary, it minimizes the sum of absolute changes in the variables, slacks and criteria. Each change must lie between zero and the corresponding change from $x$ to $y$.
4. **Reuse the move.** Every feasible decision that admits $g$ is inefficient because the criterion change is always $Cg$. The cut excludes all such decisions at once. The next candidate must also exceed $Cy$ in at least one criterion. Otherwise, $y$ dominates it or it has the same criterion vector as $y$. In the latter case the tie rule precludes a higher preference.

ECCM stops when the bounds coincide or the master proves that no improving candidate remains. With exact subproblem solutions, each nonterminal iteration excludes its candidate using a new signature from a finite family of lifted Graver certificates. This proves finite termination without computing the full Graver basis in advance. It gives no polynomial running-time guarantee. A time limit alone provides no proof of optimality.

## What makes a cut reusable?

The vector $(g,-Ag,Cg)$ records the changes in the variables, constraint slacks and criteria. For a feasible decision $x$, the move is possible exactly when

$$
x \ge (-g)_+, \qquad b-Ax \ge (Ag)_+ .
$$

The positive part is taken componentwise. The two right-hand sides form the **activation signature**. ECCM requires at least one of these inequalities to fail for an improving move.

In the manuscript’s illustrative example, adding $(2,1)$ preserves the first criterion and raises the second by two. The same move works at both $(1,0)$ and $(1,1)$. The single cut $x_1 \ge 2$ or $x_2 \ge 2$ removes both, even though the projected criterion vector $(0,2)$ dominates neither of their images.

## Four exact methods

The table describes the MATLAB implementations used in the study. The publication links identify the three comparison methods.

| Method | How it restricts the search | Random instances | Portfolio |
|---|---|---|---|
| ECCM | Reuses improving moves through signature cuts and uses bounds from feasible criterion vectors. | [Code](../Programmes_MATLAB/Random/+calibre/eccm.m) | [Code](../Programmes_MATLAB/MATLAB/+calibre/eccm.m) |
| [Jorge (2009)](https://doi.org/10.1016/j.ejor.2008.02.005) | Tests a preference maximizer for efficiency. After finding the best preference at a projected image, the next candidate must improve at least one criterion over that image. | [Code](../Programmes_MATLAB/Random/+calibre/jorge.m) | [Code](../Programmes_MATLAB/MATLAB/+calibre/jorge.m) |
| [Boland, Charkhgard and Savelsbergh (2017)](https://doi.org/10.1016/j.ejor.2016.02.037) | Decomposes criterion space into regions, processes the region with the highest preference bound and reuses previously found efficient decisions in dominance checks. | [Code](../Programmes_MATLAB/Random/+calibre/boland.m) | [Code](../Programmes_MATLAB/MATLAB/+calibre/boland.m) |
| [Zerfa and Chergui (2026), O2ES](https://doi.org/10.1111/itor.13547) | Explores a branch-and-bound tree depth first. Each child is defined by the first criterion that strictly exceeds the projected image. Bounds discard nodes that cannot improve the incumbent. | [Code](../Programmes_MATLAB/Random/+calibre/o2es.m) | [Code](../Programmes_MATLAB/MATLAB/+calibre/o2es.m) |

All four methods use the same exact search routine for the packing master and projection problems. For binary instances and the portfolio, they use MATLAB's `intlinprog`. In the packing implementations of Jorge and Boland, the projection already maximizes preference at the projected image. [File S13](../Programmes_MATLAB/S13_calls.csv) records the redundant solves avoided by reusing this value.

Since a projection, a master problem and a certificate search can take different amounts of time, compare elapsed time alongside completed subproblems. Check the final bounds separately from the returned preference, especially for runs that reach the time limit.
