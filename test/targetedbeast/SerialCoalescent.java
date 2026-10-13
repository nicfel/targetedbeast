package targetedbeast;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeDistribution;
import beast.base.inference.State;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

/**
 * Constant-size coalescent for SERIALLY SAMPLED tips, with a working {@code sample()} so it can be
 * used as the target of the detailed-balance harness via DirectSimulator.
 *
 * BEAST's own {@link beast.base.evolution.tree.coalescent.Coalescent} throws
 * UnsupportedOperationException from sample(), so it cannot drive DirectSimulator. This class both
 * scores and simulates, which is what lets the harness draw exact iid trees from the target with
 * tip dates that interleave with internal node heights -- the regime the Yule/ultrametric harness
 * can never reach.
 *
 * Density (constant population size N, sampling times fixed): walking events in time order,
 *   logP = sum over intervals of ( -k(k-1)/2 * dt / N )  -  (#coalescences) * log(N)
 * where k is the number of extant lineages in the interval.
 */
@Description("Constant-size serially-sampled coalescent that can both score and simulate a tree.")
public class SerialCoalescent extends TreeDistribution {

    final public Input<Double> popSizeInput = new Input<>("popSize", "constant effective population size", 1.0);

    private double popSize;

    @Override
    public void initAndValidate() {
        popSize = popSizeInput.get();
    }

    private Tree tree() {
        return (Tree) treeInput.get();
    }

    @Override
    public double calculateLogP() {
        final Tree tree = tree();
        final int n = tree.getNodeCount();
        final double[] t = new double[n];
        final int[] type = new int[n];            // +1 sampling, -1 coalescence
        for (int i = 0; i < n; i++) {
            final Node nd = tree.getNode(i);
            t[i] = nd.getHeight();
            type[i] = nd.isLeaf() ? 1 : -1;
        }
        final Integer[] idx = new Integer[n];
        for (int i = 0; i < n; i++) idx[i] = i;
        java.util.Arrays.sort(idx, Comparator.comparingDouble(a -> t[a]));

        logP = 0;
        double prev = t[idx[0]];
        int k = 0;
        for (int ii = 0; ii < n; ii++) {
            final int i = idx[ii];
            final double dt = t[i] - prev;
            if (k >= 2 && dt > 0) logP -= k * (k - 1) / 2.0 * dt / popSize;
            if (type[i] == -1) { logP -= Math.log(popSize); k--; } else k++;
            prev = t[i];
        }
        return logP;
    }

    @Override
    public void sample(final State state, final Random random) {
        if (sampledFlag) return;
        sampledFlag = true;
        sampleConditions(state, random);

        final Tree oldTree = tree();

        // fresh leaves carrying the SAME sampling times and numbering as the configured tree
        final List<Node> pending = new ArrayList<>();
        for (Node oldLeaf : oldTree.getExternalNodes()) {
            final Node leaf = new Node(oldLeaf.getID());
            leaf.setNr(oldLeaf.getNr());
            leaf.setHeight(oldLeaf.getHeight());          // the tip DATE
            pending.add(leaf);
        }
        pending.sort(Comparator.comparingDouble(Node::getHeight));   // oldest sampled last

        final List<Node> active = new ArrayList<>();
        int nextNr = pending.size();
        int next = 0;
        double t = pending.get(0).getHeight();

        while (active.size() + (pending.size() - next) > 1) {
            while (next < pending.size() && pending.get(next).getHeight() <= t + 1e-12)
                active.add(pending.get(next++));

            final double nextSample = next < pending.size()
                    ? pending.get(next).getHeight() : Double.POSITIVE_INFINITY;
            final int k = active.size();
            final double rate = k < 2 ? 0 : k * (k - 1) / (2.0 * popSize);
            final double dt = rate > 0 ? -Math.log(random.nextDouble()) / rate : Double.POSITIVE_INFINITY;

            if (t + dt > nextSample) { t = nextSample; continue; }   // next event is a sampling
            t += dt;

            final Node a = active.remove(random.nextInt(active.size()));
            final Node b = active.remove(random.nextInt(active.size()));
            final Node parent = new Node();
            parent.setNr(nextNr++);
            parent.setHeight(t);
            parent.addChild(a);
            parent.addChild(b);
            active.add(parent);
        }

        oldTree.assignFromWithoutID(new Tree(active.get(0)));
    }

    @Override public List<String> getArguments() { return Collections.singletonList(tree().getID()); }
    @Override public List<String> getConditions() { return new ArrayList<>(); }
    @Override public boolean requiresRecalculation() { return true; }
}
