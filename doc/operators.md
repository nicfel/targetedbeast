# TargetedBeast operators: pseudocode and Hastings ratios

Reference for every operator in `src/targetedbeast/operators/`. For each class: what it
proposes, the pseudocode of `proposal()`, and the Hastings ratio it returns (as a log).

---

## 0. Notation and conventions

| symbol | meaning |
|---|---|
| $x, y$ | state before / after the proposal |
| $h(v)$ | height (age) of node $v$ |
| $\ell(v) = h(\mathrm{pa}(v)) - h(v)$ | branch duration above $v$; $\ell(\text{root}) = 0$ |
| $i$ | the node whose subtree is moved; $p = \mathrm{pa}(i)$, $C_{iP}$ = sibling of $i$, $P_{iP} = \mathrm{pa}(p)$ |
| $j$ | the regraft target edge (the edge above node $j$), $j_P = \mathrm{pa}(j)$ |
| $w(v)$ | `EdgeWeights.getEdgeWeights(v)` — parsimony/consensus mutation load on the edge above $v$ |
| $W = \sum_{v \neq \text{root}} w(v)$ | node-selection normaliser |
| $D(i,k)$ | `EdgeWeights.getTargetWeights(i, ...)` — sequence *closeness* of edge $k$ to the pruned subtree $i$ (large = similar) |
| $'$ | the same quantity recomputed in the post-move state $y$ |

Every operator returns

$$\log \mathrm{HR} \;=\; \log\frac{q(x \mid y)}{q(y \mid x)} \;+\; \log |J| .$$

**Two mechanics recur throughout and are worth stating once.**

**(a) Weighted categorical draw.** All "targeted" choices are the same linear scan:

```
draw(weights):
    W  <- sum(weights)
    u  <- Uniform(0, W)
    return smallest k with  weights[0..k] cumulative > u
    # contributes  -log(weights[k] / W)  to logHR forward
    #              +log(weights'[k'] / W') to logHR for the reverse choice
```

**(b) Why some scale moves carry a $-2$ and others do not.** Two scale kernels are used.

* *Uniform reciprocal* (`getScaler()` in `IntervalScaleOperator`): $s = f + U(0,1)\,(1/f - f)$,
  $u \mapsto s$. Reversing needs $\tilde s = 1/s$, i.e. $\tilde u = (1/s - f)/(1/f - f)$, so
  $|\mathrm{d}\tilde u / \mathrm{d}u| = 1/s^{2}$. Scaling $k$ coordinates therefore gives
  $\mathrm{HR} = s^{k}\cdot s^{-2} = s^{k-2}$.
* *Log-symmetric* (`getScalerExp()`, and the Bactrian `KernelDistribution.getScaler`, which is
  $s = \exp(\sigma X)$ with $X$ symmetric about $0$): $\log s$ is symmetric, the forward and
  reverse kernel densities are equal, and the Hastings ratio is the pure Jacobian $s^{k}$ — **no
  $-2$**.

That is exactly the difference between `IntervalScaleOperator` (`(numbers - 2) log s`) and
`BactrianIntervalScaleOperator` (`numbers * log s`); both are correct for their own kernel.

---

## 1. Mutation-weighted node selection (`ConsensusWeights`)

Not an operator itself — it supplies the mutation-weighted node-selection terms that the targeted
moves share. The weight of the edge above `v` is offset and capped:

$$w(v) = \text{minWeight} + \min(\text{maxWeight},\, m_v)$$

where $m_v$ = `getEdgeMutations(v)`. The offset keeps zero-mutation edges reachable, so a
perfectly placed subtree still has a non-zero reverse proposal probability; the cap stops a few
mutation-rich edges from monopolising the draw. It is an additive offset, not a floor — a floor
would collapse every edge with $0 < m_v \le \text{minWeight}$ onto `minWeight`, which
`WeightBasedNodeRandomizer` would then misread as a zero-mutation edge via its `minEdgeWeight()`
eligibility test.

```
getNodeToOperate():                           # forward selection
    M  <- sum over non-root v of w(v)
    v  <- draw proportional to w(v)
    logHR -= log( w(v) / M )
    return v

getReverseNodeToOperateContribution(v):       # reverse selection, called after the move
    edgeWeights.updateByOperator()            # refresh mutation counts on the new tree
    M' <- sum over non-root k of w'(k)
    logHR += log( w'(v) / M' )
```

$$\log \mathrm{HR}_{\text{select}} = \log\frac{w'(i) / M'}{w(i) / M}$$

Target selection uses a second quantity over the consensus vectors: `getTargetWeightsInteger`
returns

$$d(i,k) = \frac{1}{\text{minWeight} + \|c_i - c_k\|_1}$$

which `TargetedWilsonBalding` squares before normalising, so `minWeight` sets both offsets.
`doReplacementMove(...)` performs the standard SPR re-wiring plus the dirty-flag walk to the MRCA;
it does not contribute to the HR.

---

## 2. `TargetedWilsonBalding`

Subtree-prune-and-regraft. The moved subtree is chosen by mutation load; the regraft edge is chosen
by sequence similarity, evaluated on the tree **with subtree $i$ pruned out** so the choice is not
biased by $i$'s own contribution to the consensus. The new attachment height is uniform on the
target edge.

Two selection modes, differing only in how the subtree to move is chosen; the target edge is
chosen by `getTargetWeightsInteger` in both:

| `useEdgeLength` | method | node weight $w(v)$ |
|---|---|---|
| `true` | `LengthWeightedTreeProposal` | $\ell(v)$ (branch duration) |
| `false` (default) | `EdgeWeightsTreeProposal` | `edgeWeights.getEdgeWeights(v)` |

```
proposal():
    # --- 1. pick the subtree to move -------------------------------------
    W  <- sum over non-root v of w(v)
    i  <- draw proportional to w(.)
    logHR -= log( w(i) / W )
    p <- parent(i);  if p is root: reject

    # --- 2. candidate regraft edges --------------------------------------
    C <- { v != root : h(parent(v)) > h(i) }        # edges spanning i's height
    if C empty: reject
    CiP <- sibling(i)
    anc <- ancestors of i that lie in C

    edgeWeights.prestore()
    edgeWeights.updateByOperatorWithoutNode(i, anc)  # consensus WITHOUT subtree i
    C <- C \ {p, i}
    d[k] <- D(i, k)^2   for k in C
    d[CiP] <- 0                                      # cannot re-pick the current sibling

    # --- 3. pick the target ----------------------------------------------
    j <- draw proportional to d
    logHR -= log( d[j] / sum(d) )
    edgeWeights.reset()
    jP <- parent(j)
    if j is root or jP == p or j == p or jP == i: reject

    # --- 4. new attachment height (uniform on the target edge) -----------
    newRange <- h(jP) - max(h(i), h(j))
    oldRange <- h(PiP) - max(h(i), h(CiP))
    h(p) <- max(h(i), h(j)) + U(0,1) * newRange
    logHR += log( newRange / |oldRange| )

    # --- 5. re-wire -------------------------------------------------------
    replace(PiP, p, CiP);  replace(p, CiP, j);  replace(jP, j, p)
    mark MRCA(PiP, p) dirty

    # --- 6. reverse node-selection term ----------------------------------
    edgeWeights.prestore(); edgeWeights.updateByOperator()
    W' <- sum over non-root k of w'(k)
    logHR += log( w'(i) / W' )

    # --- 7. reverse target-selection term --------------------------------
    #     mirror of steps 2-3, evaluated in state y, target = the OLD sibling CiP
    C' <- { v != root : h'(parent(v)) > h(i) } \ {parent'(i), i}
    edgeWeights.updateByOperatorWithoutNode(i, ancestors of i in C')
    d'[k] <- D'(i,k)^2;   d'[new sibling of i] <- 0
    if CiP not in C' or new sibling not in C': reject
    logHR += log( d'[CiP] / sum(d') )
    edgeWeights.reset()

    return logHR
```

$$
\log \mathrm{HR}
= \underbrace{\log\frac{w'(i)/W'}{w(i)/W}}_{\text{which subtree}}
\;+\; \underbrace{\log\frac{d'(C_{iP})/\sum_k d'_k}{d(j)/\sum_k d_k}}_{\text{which target edge}}
\;+\; \underbrace{\log\frac{h(j_P) - \max(h(i), h(j))}{h(P_{iP}) - \max(h(i), h(C_{iP}))}}_{\text{attachment height}}
$$

with $d_k = D(i,k)^2$ computed on the $i$-pruned tree and $d_{C_{iP}} \equiv 0$ (resp.
$d'_{\text{new sibling}} \equiv 0$).

**Notes**

* In `LengthWeightedTreeProposal` the reverse normaliser is updated incrementally as
  $W' = W - \ell(i) + \ell'(i)$. That is exact: an SPR changes total tree length by exactly
  $h'(p) - h(p)$, which is precisely $\ell'(i) - \ell(i)$.
* Zeroing the sibling's weight in *both* directions is what makes the target term a proper
  mirror — forward cannot re-select $C_{iP}$, reverse cannot re-select the new sibling.
* `siblingDistance` is computed and never used (dead local).

---

## 3. `TargetedWilsonBaldingRates`

Identical to `TargetedWilsonBalding` (same two modes, same three HR terms), with one addition:
the clock rate on the moved stem is co-scaled so that the genetic branch length
$r_i \cdot \ell(i)$ is preserved, which keeps the tree likelihood of that edge unchanged.
`rates` is a required input. Optional `sqrtWeights` replaces $w(v)$ by $\sqrt{w(v)}$ in the
node-selection draw (both directions), so a handful of very high-mutation edges do not dominate.

```
    ... steps 1-6 exactly as TargetedWilsonBalding ...

    # constant-distance rate co-scale on the moved stem
    r_i <- r_i * oldLen(i) / newLen(i)
    logHR += log( oldLen(i) / newLen(i) )

    ... step 7 exactly as TargetedWilsonBalding ...
```

$$
\log \mathrm{HR} = \log \mathrm{HR}_{\text{WilsonBalding}}
\;+\; \underbrace{\log \frac{\ell(i)}{\ell'(i)}}_{\text{Jacobian of } r_i \,\mapsto\, r_i \ell(i)/\ell'(i)}
$$

Only the stem $i$ is co-scaled — deliberately. Co-scaling the sibling and target edges as well
rescales several rates by large factors whenever a reattached edge becomes short, which wrecks the
rate prior and the acceptance rate.

---

## 4. `RangeSlide`

A subtree slide that moves $p$ a *fixed tree-path distance* $\delta$ away from its current
position, in any direction, and then picks uniformly among all edges reached at exactly that
distance. Because the reachable set is enumerated identically in both directions, the HR is just
the ratio of the two set sizes.

Node-selection weight `nodeWeight(v)` is configurable:

| mode | $w(v)$ |
|---|---|
| `weightByBranchLength` | $\ell(v)$ — reaches long-branch tips that carry no mutations |
| `uniform`, or no `edgeWeights` | $1$ |
| `sqrtWeights` | $\sqrt{w(v)}$ |
| default | $w(v)$ |

```
collectTargets(start, distLeft, isUp):        # recursive enumeration at exact path distance
    if start is a leaf:
        return { start -> h(parent) - distLeft }  if ell(start) > distLeft  else {}
    if isUp:
        if start is root:            return { start -> h(start) + distLeft }
        if ell(start) > distLeft:    return { start -> h(start) + distLeft }
        distLeft -= ell(start)
        return collectTargets(parent(start),  distLeft, up)
             + collectTargets(sibling(start), distLeft, down)
    else:
        if ell(start) > distLeft:    return { start -> h(parent(start)) - distLeft }
        distLeft -= ell(start)
        return collectTargets(left(start), distLeft, down)
             + collectTargets(right(start), distLeft, down)

proposal() / doStep():
    if rates != null: oldLen[k] <- ell(k) for all k

    # --- 1. pick the subtree ---------------------------------------------
    W <- sum over non-root v of nodeWeight(v)
    i <- draw proportional to nodeWeight
    logHR -= log( w(i) / W )
    p <- parent(i);  CiP <- sibling(i);  PiP <- parent(p)

    # --- 2. enumerate targets at distance delta --------------------------
    delta <- |kernelDistribution.getRandomDelta(0, NaN, size)|
    T <- collectTargets(p, delta, up) + collectTargets(CiP, delta, down)
    T <- { t in T : height(t) >= h(i) }          # attachment must stay above i
    if T empty: reject

    # --- 3. uniform target -----------------------------------------------
    (target, newHeight) <- uniform element of T
    logHR -= log( 1 / |T| )

    # --- 4. re-wire (handles new-root and was-root cases) ----------------
    if target not in {p, CiP}:  standard SPR re-wire, update root if needed
    h(p) <- newHeight

    # --- 5. reverse target set, same delta, same height floor ------------
    T' <- collectTargets(p, delta, up) + collectTargets(sibling'(i), delta, down)
    T' <- { t in T' : height(t) >= h(i) }
    logHR += log( 1 / |T'| )

    # --- 6. reverse node-selection term ----------------------------------
    edgeWeights.prestore(); edgeWeights.updateByOperator()
    W' <- sum over non-root k of nodeWeight'(k)
    logHR += log( w'(i) / W' )

    # --- 7. optional constant-distance rate co-scale on the stem ---------
    if rates != null and oldLen(i) > 0 and newLen(i) > 0:
        r_i <- r_i * oldLen(i) / newLen(i)
        logHR += log( oldLen(i) / newLen(i) )

    return logHR
```

$$
\log \mathrm{HR}
= \log\frac{w'(i)/W'}{w(i)/W}
\;+\; \log\frac{|T|}{|T'|}
\;+\; \Big[\log\frac{\ell(i)}{\ell'(i)}\Big]_{\text{if } \texttt{rates}}
$$

**Notes**

* $\delta$ is drawn from a symmetric kernel and the *same* $\delta$ is used to enumerate $T'$, so
  the step-size density cancels and never appears in the HR.
* The height floor $h(i)$ is the same pre- and post-move ($h(i)$ does not change), so the filter is
  a genuine mirror.
* The alternative `doWeightedStep` (targeted rather than uniform choice among $T$) is present but
  `useWeightedStep=true` throws — its reverse term does not reliably re-identify the original
  target when a sibling edge has length 0.

---

## 5. `WeightedWideOperator`

A "wide" exchange: pick a subtree, then reattach it to any edge alive **at the current height of
$p$**. $h(p)$ never changes, so there is no height term and no Jacobian.

```
weightedProposal():                                  # when edgeWeights is supplied
    W <- sum over non-root v of nodeWeight(v)         # w(v) or sqrt(w(v))
    i <- draw proportional to nodeWeight
    logHR -= log( w(i) / W )
    p <- parent(i);  if p is root: reject
    CiP <- sibling(i)

    C <- { v != root : h(v) < h(p) < h(parent(v)) }   # edges alive at height h(p)
    if C empty: reject
    C <- C + {CiP}                                    # the current attachment
    d[k] <- D(i,k)^2  for k in C

    j <- draw proportional to d
    logHR -= log( d[j]   / sum(d) )
    logHR += log( d[CiP] / sum(d) )                   # reverse target term
    if j is root or parent(j)==p or j==p or parent(j)==i: reject

    standard SPR re-wire;  mark MRCA dirty

    edgeWeights.prestore(); edgeWeights.updateByOperator()
    W' <- sum over non-root k of nodeWeight'(k)
    logHR += log( w'(i) / W' )
    return logHR

unweightedProposal():                                 # when edgeWeights is absent
    i <- uniform over all nodes;  if root: reject
    C <- { v != root : h(v) < h(p) < h(parent(v)) };  if empty: reject
    j <- uniform over C
    ... same validity checks and re-wire ...
    return 0
```

$$
\log \mathrm{HR}_{\text{weighted}}
= \log\frac{w'(i)/W'}{w(i)/W} \;+\; \log\frac{D(i,C_{iP})^{2}}{D(i,j)^{2}},
\qquad
\log \mathrm{HR}_{\text{unweighted}} = 0 .
$$

The two target terms share the same normaliser $\sum_k d_k$, so it cancels and only the ratio of
the two squared distances survives.

**Note.** Unlike `TargetedWilsonBalding`, the target weights here are computed on the **unpruned**
tree, and the reverse target probability is evaluated with the **pre-move** distance vector. That
is exact when the target-weight vector and the candidate set $C$ are unchanged by the move — which
holds for the candidate set, since $h(p)$ is untouched. The unweighted variant likewise books no
$|C|$ term.

---

## 6. `WeightBasedNodeRandomizer`

A burst of $K$ NNI swaps restricted to nodes sitting on near-zero-mutation edges, i.e. topology
rearrangements the data cannot distinguish. Optionally does an ORC constant-distance rate rescale.

Eligibility (identical in the forward scan and the reverse recheck — this is what makes the count
a valid mirror):

$$
v \in \mathcal{C} \iff
\begin{cases}
v \text{ is internal, not root, } \mathrm{pa}(v) \text{ not root} \\
h(\text{uncle}(v)) \le h(\mathrm{pa}(v)) \\
w(v) \le \lambda \ \text{ and } \ w(\mathrm{pa}(v)) \le \lambda,
\quad \lambda = \texttt{minEdgeWeight()}
\end{cases}
$$

```
proposal():
    K <- ceil( nodeCount * percentage )
    C <- { v : isEligible(v) };  if |C| == 0: reject

    repeat K times:
        j  <- uniform over C
        par <- parent(j);  sib <- sibling(j)
        gp  <- parent(par); unc <- uncle(j)

        exchangeNodes(sib, unc, par, gp)            # NNI: sib <-> unc
        mark gp dirty

        if rates != null:                            # constant-distance co-scale
            tOldSib <- h(par)-h(sib);  tNewSib <- h(gp)-h(sib)
            tOldUnc <- h(gp)-h(unc);   tNewUnc <- h(par)-h(unc)
            if tNewSib <= 0 or tNewUnc <= 0: reject
            r_sib <- r_sib * tOldSib/tNewSib
            r_unc <- r_unc * tOldUnc/tNewUnc
            logHR += log(tOldSib/tNewSib) + log(tOldUnc/tNewUnc)

        # incremental recount: only sib, unc, their children and j's children can change status
        C' <- C updated over { sib, unc, children(sib), children(unc), children(j) }
        logHR += log( |C| / |C'| )
        C <- C'

    return logHR
```

$$
\log \mathrm{HR}
= \log\frac{|\mathcal{C}_{0}|}{|\mathcal{C}_{K}|}
\;+\; \sum_{k=1}^{K}\Big[\log\frac{t^{\text{old}}_{\text{sib},k}}{t^{\text{new}}_{\text{sib},k}}
 + \log\frac{t^{\text{old}}_{\text{unc},k}}{t^{\text{new}}_{\text{unc},k}}\Big]
$$

The per-step counts telescope: only the candidate-set size before the first swap and after the last
one survive.

**Notes**

* Heights are unchanged by an NNI, so only the sibling and uncle edges change *duration*; those are
  the only two rates rescaled, and their Jacobian is the sum above.
* Edge weights are *not* refreshed between the $K$ sub-swaps; by construction the edges involved
  carry $\le \lambda$ mutations, so their weights are treated as unchanged.
* `newNarrow(...)` is legacy, unused by `proposal()`.

---

## 7. `HeightBasedNodeRandomizer`

Same structure as §6, but candidacy is by *time* rather than by mutations: an internal node is a
candidate if its older child is very close to it in age. No edge weights, no rates.

```
proposal():
    L      <- total tree length
    limit  <- L * (percentage + 1e-6)
    K      <- floor(nodeCount * percentage) + 1

    C <- { g internal : not both children leaves,
                        older child 'a' is internal,
                        h(g) - h(a) < limit }

    repeat K times:
        if |C| == 0: reject
        g   <- uniform over C
        par <- older child of g;  unc <- younger child of g
        if par is a leaf: reject                     # dated tips
        i   <- uniform over { left(par), right(par) }   # symmetric, cancels

        exchangeNodes(i, unc, par, g);  mark g dirty

        recheck candidacy of par only  ->  |C'|
        logHR += log( |C| / |C'| )
        C <- C'

    return logHR
```

$$\log \mathrm{HR} = \log\frac{|\mathcal{C}_{0}|}{|\mathcal{C}_{K}|}$$

**Why rechecking `par` alone is sufficient.** The NNI leaves all heights fixed and total tree length
invariant (the sibling gains exactly what the uncle loses), so `limit` is constant across the
sweep. After the swap $g$'s children are `par` and `i` with $h(i) < h(\text{par})$, so $g$'s older
child — and therefore $g$'s own candidacy — is unchanged; `unc` and `i` keep their own heights and
children. Only `par` swapped a child, so only `par` can change status. The uniform 1-of-2 choice of
`i` is symmetric and contributes nothing.

---

## 8. `NodeRandomizer2` (and `NodeRandomizer22`)

$K$ NNI swaps where the grandparent is chosen by a soft mutation-based weight rather than a hard
candidate set: eligible nodes get weight $1$, everything else gets a small floor $\epsilon$ so the
reverse move always has positive probability.

$\epsilon = 0.01$ in `NodeRandomizer2`, $\epsilon = 0.001$ in `NodeRandomizer22` (otherwise the two
classes are identical bar debug printing).

```
proposal():
    K <- floor( nodeCount * percentage )
    repeat K times: logHR += singleProposal()

singleProposal():
    # --- forward weights over grandparents -------------------------------
    for each internal g with internal older child a:
        dev[g] <- 1        if w(a) <= limit          # limit = minEdgeWeight(), or mutLimit input
                  epsilon  otherwise                 # keeps the reverse move reachable
    g <- draw proportional to dev
    logHR -= log( dev[g] / sum(dev) )

    # --- the swap (newNarrow) --------------------------------------------
    par <- older child of g;  unc <- younger child of g
    if par is a leaf: reject
    i   <- uniform over { left(par), right(par) }     # symmetric, cancels
    exchangeNodes(i, unc, par, g);  mark g dirty

    # --- reverse weights, same node g ------------------------------------
    edgeWeights.prestore(); edgeWeights.updateByOperator()
    recompute dev' over the new tree
    logHR += log( dev'[g] / sum(dev') )
    edgeWeights.reset()
    return logHR
```

$$
\log \mathrm{HR} = \sum_{k=1}^{K}
\log\frac{\mathrm{dev}'_{k}(g_k) \big/ \sum_v \mathrm{dev}'_{k}(v)}
          {\mathrm{dev}_{k}(g_k) \big/ \sum_v \mathrm{dev}_{k}(v)}
$$

The reverse move is the NNI at the *same* grandparent $g_k$, which is why the same index appears in
numerator and denominator. `newNarrow` computes `validGP`/`validGPafter` but returns $0$ — the
classic narrow-exchange $\log(\text{validGP}/\text{validGP}')$ correction is commented out, and is
unnecessary here because the grandparent is drawn from the explicit `dev` distribution that is
already booked in both directions. Note that `reset()` rolls the weight cache back to the
pre-update snapshot after the reverse term is read.

---

## 9. `IntervalScaleOperator`

Scales the *intervals* $h(v) - \max_c h(c)$ between a node and its oldest child, rather than the
heights themselves — so leaf ages are preserved exactly and the move is safe for dated tips.

### Mode A — one shared scaler (`scaleAllNodesIndependently = false`)

```
proposal():
    s  <- getScaler()                       # Uniform reciprocal: f + U(0,1)*(1/f - f)
    L  <- tree length
    m  <- resampleNodeHeight(root, s)       # recursion below; returns #internal nodes touched
    L' <- tree length
    a  <- L' / L                            # realised scaler

    logHR <- (m - 2) * log(s)

    for each 'down' parameter:  d <- d / a;   logHR -= log(a)
    for each 'up'   parameter:  u <- u * a;   logHR += log(a)
    return logHR

resampleNodeHeight(v, s):                   # post-order, so children move first
    if v is a leaf: return 0
    m <- 1 + resample(left(v), s) + resample(right(v), s)
    interval <- h(v) - max(h(left), h(right))       # captured BEFORE children moved
    h(v) <- max(h(left(v)), h(right(v))) + interval * s
    return m
```

$$
\log \mathrm{HR} = (m-2)\log s \;-\; n_{\text{down}}\log a \;+\; n_{\text{up}}\log a,
\qquad a = \frac{L'}{L}
$$

with $m$ the number of internal nodes. The $-2$ is the reciprocal-kernel correction from §0(b).

### Mode B — independent per-node scalers (`scaleAllNodesIndependently = true`)

Each internal node gets its own log-normal scaler, optionally with a step size *inversely*
proportional to the mutations on its two child edges — nodes whose position is well determined by
the data move less.

```
resampleNodeHeight(v):
    if v is a leaf: return 0
    logHR <- resample(left(v)) + resample(right(v))
    if edgeWeights != null:
        s <- exp( Normal(0, 1) * scaleFactor / (w(left(v)) + w(right(v))) )
    else:
        s <- exp( Normal(0, 1) * scaleFactor )
    interval <- h(v) - max(h(left), h(right))
    h(v) <- max(h(left), h(right)) + interval * s
    logHR += log(s)
    return logHR
```

$$\log \mathrm{HR} = \sum_{v \,\text{internal}} \log s_v$$

Pure Jacobian: the kernel is symmetric in $\log s$, and the per-node step size depends only on
parsimony weights, which node heights do not change — so the forward and reverse kernel densities
are identical. `up`/`down` are ignored in this mode.

Tuning: `scaleFactor` is the log-SD in mode B and is coerced in log space (no $\le 1$ ceiling); in
mode A it stays in $(0,1)$ and is coerced on the logit scale.

---

## 10. `BactrianIntervalScaleOperator`

`IntervalScaleOperator` with a Bactrian (bimodal, log-symmetric) kernel in place of both scalers,
plus sampled-ancestor support.

```
getScaler()          -> kernelDistribution.getScaler(0, 1, scaleFactor)        # = exp(sigma * X)
getScalerExp(f)      -> exp( kernelDistribution.getRandomDelta(0, 0, scaleFactor * f) )
```

Differences from §9:

1. **No $-2$.** The Bactrian scaler is $s = \exp(\sigma X)$ with $X$ symmetric about $0$, so the
   proposal density ratio is $1$ and the HR is the bare Jacobian:

   $$\log \mathrm{HR}_{\text{mode A}} = m \log s \;-\; n_{\text{down}}\log a \;+\; n_{\text{up}}\log a$$

2. **Fake nodes are skipped.** `if (!node.isFake())` — sampled-ancestor nodes are not rescaled and
   are not counted in $m$, so the exponent matches the number of coordinates actually moved.

3. A guard throws if a rescaled node would drop below a child.

Mode B is unchanged in form:

$$\log \mathrm{HR}_{\text{mode B}} = \sum_{v \text{ internal, not fake}} \log s_v$$

---

## 11. `IntervalRateCoScaler`

Four mutually exclusive modes, selected by which inputs are supplied. Modes 3 and 4 are exactly
§9's modes B and A. The interesting ones are 1 and 2.

### Mode 1 — `branchRates` **and** `stdev`: prior-preserving rotation

The problem: scaling node heights changes every branch duration, so naively rescaling all rates to
preserve $r\ell$ moves the whole rate vector and blows up the lognormal rate prior by $O(n)$. The
fix: after scaling the intervals, **rotate** the log-rate residual vector toward the
distance-compensating direction, by an angle that is a tunable step size.

Write $z_v = \log r_v$, $m_0 = \overline{z}$, residual $c = z - m_0 \mathbf{1}$. The lognormal rate
prior depends on $z$ only through $\sum z_v$ and $\sum z_v^2$, i.e. only through $m_0$ and $\|c\|$.
Any map preserving both leaves the rate prior **exactly** invariant — and a rotation of $c$ is such
a map.

```
proposal()  [branchRates != null and stdev != null]:
    # (1) scale intervals, independently per node, as in mode B
    oldLen[v] <- ell(v)  for all v
    heightLogJ <- resampleNodeHeight(root)              # = sum_v log s_v
    if any new branch length <= 0: reject

    # (2) build the rotation plane
    z[v]     <- log r_v ;                 m0 <- mean(z)
    delta[v] <- log( oldLen[v] / newLen[v] ),  delta[root] = 0
    dBar     <- mean(delta)
    c <- z - m0        (mean zero)
    d <- delta - dBar  (mean zero)
    if ||c||^2 == 0: reject                              # all rates identical
    g <- (d . c)/||c|| ;   m <- sqrt(||d||^2 - g^2)      # = |d_perp|
    if m^2 ~ 0: return heightLogJ                        # no rotation direction; heights only

    # (3) rotate c toward d by a symmetric random angle
    theta <- Normal(0, 1) * scaleFactor
    if g*sin(theta) - m*cos(theta) >= 0: reject          # reversibility guard, see below
    e2  <- (d - ((d.c)/||c||^2) c) / m                   # unit vector, orthogonal to c
    c'  <- cos(theta) * c + sin(theta) * ||c|| * e2
    r_v <- exp(m0 + c'_v)   for all v;  reject if out of bounds

    # (4) Jacobian of the rotation as a map of residual space
    beta <- cos(theta) - sin(theta) * g/m
    s    <- sin(theta) / beta ;   k <- g/m
    det2 <- (1 + s*k)^2 + s^2
    logJrates <- (dim - 1) * log|beta| + log(det2)

    return heightLogJ + logJrates
```

$$
\log \mathrm{HR}
= \underbrace{\sum_{v} \log s_v}_{\text{interval scaling}}
\;+\; \underbrace{(D-1)\log|\beta| \;+\; \log\big[(1+sk)^2 + s^2\big]}_{\text{rotation Jacobian}},
$$

$$
\beta = \cos\theta - \frac{g}{m}\sin\theta, \qquad
s = \frac{\sin\theta}{\beta}, \qquad
k = \frac{g}{m}, \qquad D = \dim(\texttt{rates}) .
$$

*Reversibility guard.* The reverse move sees the lengths swapped, hence $d \mapsto -d$, and the
rotated residual $c'$ — which spans the same plane — and retraces $c$ with angle $+\theta$. That
only holds if the rotation has not carried $c$ past $d$, i.e. if
$\operatorname{sign}(g\sin\theta - m\cos\theta) < 0$. Inside that region the reverse proposal is
itself in the region (its value is $-m < 0$), so the move is a closed involution; proposals
outside have no matching reverse and must be rejected to preserve detailed balance.

$\theta$ is drawn from a symmetric density, so the angle kernel contributes nothing; the rotation
preserves $m_0$ and $\|c\|$ exactly, so `stdev` and the rate prior are untouched — the whole cost
of the move lands in the likelihood, where it is step-size tunable.

### Mode 2 — `branchRates`, no `stdev`: naive constant-distance co-scale

```
resampleNodeHeight(v, rates):
    if v is a leaf: return 0
    oldLenL <- ell(left(v));  oldLenR <- ell(right(v))
    logHR <- resample(left(v), rates) + resample(right(v), rates)
    s <- getScalerExp()
    interval <- h(v) - max(h(left), h(right))
    h(v) <- max(h(left), h(right)) + interval * s
    logHR += log(s)
    r_left  <- r_left  * oldLenL / newLenL ;  logHR -= log(newLenL / oldLenL)
    r_right <- r_right * oldLenR / newLenR ;  logHR -= log(newLenR / oldLenR)
    return logHR
```

$$
\log \mathrm{HR} = \sum_{v \,\text{internal}} \left[ \log s_v
+ \log\frac{\ell(\mathrm{left}(v))}{\ell'(\mathrm{left}(v))}
+ \log\frac{\ell(\mathrm{right}(v))}{\ell'(\mathrm{right}(v))} \right]
$$

Every child branch's rate is rescaled to hold $r\ell$ fixed. Correct, but this is the mode whose
$O(n)$ rate-prior penalty motivated mode 1.

### Modes 3 and 4

Identical to `IntervalScaleOperator` mode B and mode A respectively, including the $(m-2)\log s$
exponent and the `up`/`down` terms.

---

## 12. `AdaptableOperatorSampler`

A meta-operator: it holds a list of sub-operators, learns which one moves the target parameters
(or tree topology, under a `treeMetric`) fastest per unit runtime, and delegates to it.

```
proposal():
    if count > maxMoves: reject
    record state before (parameter values, or tree copies if a treeMetric is set)
    update running mean / sum-of-squares of each tracked parameter
    probs <- getOperatorCumulativeProbs()      # uniform during burnin; learned afterwards
    k     <- sample an operator index from probs
    remember k and the start time
    return operators[k].proposal()             # <-- the sub-operator's own HR, passed through

accept() / reject():
    record the achieved squared jump distance (or tree distance) and the elapsed runtime for k,
    and update k's weight accordingly
```

$$\log \mathrm{HR} = \log \mathrm{HR}_{\text{selected sub-operator}}$$

**Why no mixture term appears.** The selection weights are updated only in `accept()`/`reject()`,
i.e. *after* the accept/reject decision, and they depend on accumulated summary statistics rather
than on the current state. Each sub-operator is therefore applied as its own reversible kernel, and
a mixture of reversible kernels with state-independent weights is reversible — no selection
probability enters the Hastings ratio. (The adaptation is diminishing/finite-adaptation in the
usual sense, with `burnin` before learning starts and `learnin` before the learned weights are
used.)

---

## Scope

This covers `src/targetedbeast/operators/`. The seven classes in
`src/targetedbeast/altoperators/` (`SubtreeSlide2`, `SubtreeSlide5`, `Uni`, `Uniform`, `Uniform2`,
`WilsonBalding2`, `LengthConsistentUpDown`) are an alternative/legacy package and are not
documented here.
