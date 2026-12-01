# Snaking on Random Graphs

MATLAB code for studying **localized patterns and snaking on networks**. The model is a cubic–quintic lattice dynamical system on a graph:

$$
\dot u = d\,L u - \mu u + 2u^3 - u^5,
$$

Here $L$ is the graph Laplacian, $d$ is the coupling strength and $\mu$ is the bifurcation parameter. In the weak-coupling limit, localized solutions grow by recruiting one node at a time onto the upper stable branch. This produces a snaking bifurcation diagram whose folds sit near $\mu = 0$ and $\mu = 1$.

The code does two things:

1. **Predicts the snaking diagram combinatorially.** The prediction comes from the graph structure alone. Starting from an initially excited node (the *SDN*), it applies the recruitment conditions at the $\mu=0$ and $\mu=1$ folds to decide which node is excited next and whether the branch keeps snaking up or turns back down. When it turns back, the result is a pseudo-isola.
2. **Runs statistics over Erdős–Rényi–Gilbert random graphs $G(N,p)$.** For each graph it records the number of branches, how often an isola forms, and how isola formation depends on the degree of the initial SDN.

Numerical continuation of the full system is included as a sanity check on the combinatorial predictions.

---

## Repository contents

### Combinatorial branch prediction

| File | Description |
|---|---|
| `get_branches.m` | Given an adjacency matrix `A` and an initial SDN, it repeatedly recruits nodes until the branch turns down or a tie occurs. It returns the number of branches (the number of nodes on the stable branch, including the initial SDN) and a 2×1 tie indicator (a tie at $\mu=0$ or at $\mu=1$). |
| `get_excited_node.m` | Carries out one recruitment step. At $\mu=0$ it finds the non-SDN node that joins the unstable branch. At $\mu=1$ it checks whether that node moves to the stable branch (snakes up) or the trivial branch (turns down). |
| `sort_by_sdn.m` | Sorts the nodes into the sets $A^m$ of non-SDNs connected to $m$ SDNs ($\mu=0$), or finds the SDN with the most non-SDN neighbours ($\mu=1$). |

### Statistics over random graphs

| File | Description |
|---|---|
| `driver.m` | Script that sweeps $p \in [0.1, 0.9]$, calls `isola_formation_fixed_p` at each value, and plots the mean ± std number of branches, the number of ties, and the proportion of isolas against $p$. |
| `isola_formation_fixed_p.m` | For a fixed $p$, samples `n` connected graphs $G(N,p)$ and uses **every** node of each graph as the initial SDN. It computes branch statistics (excluding runs that end in a tie) and the proportion of isolas. With `plotting = 1` it plots the proportion of isolas against SDN degree, overlaid on the binomial degree distribution and the predicted transition degree, together with a log-scale histogram of branch counts, and saves the counts to `num_branches_<p>.mat`. The random seed is fixed with `rng(10)`. |

### Numerical continuation (validation)

| File | Description |
|---|---|
| `test_func.m` | Compares `get_branches` with full numerical continuation on random graphs and stops at the first disagreement. |
| `continuation.m` | Runs pseudo-arclength continuation in $\mu$ from a single excited node. It counts upward crossings of $\mu = 0.5$ to get the number of branches and can plot the bifurcation diagram, a solution heat map and the graph. |
| `RHS.m` | Right-hand side of the lattice system, with its Jacobian and a finite-difference parameter derivative. |
| `TangentContinuation.m` | Tangent-predictor / Newton-corrector pseudo-arclength continuation. |
| `SecantContinuation.m` | Secant-predictor pseudo-arclength continuation (an alternative to the tangent version). |
| `brewermap.m` | ColorBrewer colormaps, used for the heat maps. |

### Call graph

```
driver ──► isola_formation_fixed_p ──► get_branches ──► get_excited_node ──► sort_by_sdn
test_func ──► continuation ──► TangentContinuation ──► RHS
          └─► get_branches ──► …
```

---

## Requirements

- MATLAB R2023b or later. `yscale` needs R2023b; `clim`, `tiledlayout` and `width` need earlier releases.
- **Optimization Toolbox** for `fsolve` (used in continuation)
- **Statistics and Machine Learning Toolbox** for `binopdf` (used in `isola_formation_fixed_p`)

---

## Usage

**Sweep over edge probability:**
```matlab
driver
```

**Isola formation for one value of p** (here 200 graphs on 100 nodes, with plots):
```matlab
[mean_b, std_b, num_ties, prop_isolas] = isola_formation_fixed_p(0.5, 200, 100, 1);
```

**Single graph, single SDN:**
```matlab
N = 50; p = 0.5;
A = triu(rand(N) < p, 1); A = A + A';         % check connectivity with conncomp(graph(A))
[num_branches, is_tie] = get_branches(A, 1);   % node 1 as the initial SDN
```

**Check against continuation:**
```matlab
num_branches_cont = continuation(A, 1, 1);   % 1 = plot bifurcation diagram
test_func(100)                               % 100 random trials
```

### Notes on conventions

- `num_branches` from `get_branches` counts **all** nodes on the stable branch, including the initial SDN. A value of `2` means a pseudo-isola.
- `continuation` counts the excited nodes **excluding** the SDN, so `0` means an isola. This is why `test_func` compares `num_branches - 2` with the continuation result.
- Runs that end in a tie (when the recruitment condition doesn't pick out a unique node) are flagged and left out of the summary statistics.
- In `continuation.m` the coupling is $d = 0.01$ and continuation starts at $\mu = 0.2$, with step size `0.001` for `10000` steps. If you see the warning *"Did not calculate all upwards branches"*, increase `nsteps`.

---

## Credits

- **Author:** Malindi Whyte, Division of Applied Mathematics, Brown University (advisor: Björn Sandstede)
- **`TangentContinuation.m` and `SecantContinuation.m`** were written by [NAME], a former student of Björn Sandstede, and are included with permission.
- **`brewermap.m`** © 2016 Stephen Cobeldick, licensed under Apache 2.0. Color specifications © 2002 Cynthia Brewer, Mark Harrower, and The Pennsylvania State University.

## Citation

If you use this code, please cite:

> [Paper / preprint reference to be added]

## License

[Add license here]
