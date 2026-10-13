package targetedbeast.util;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.tree.Tree;
import beast.base.inference.Operator;
import beast.base.inference.OperatorSchedule;
import beast.base.inference.StateNode;
import targetedbeast.edgeweights.ConsensusWeights;

import java.io.FileWriter;
import java.io.PrintWriter;
import java.util.*;

/**
 * Diagnostic wrapper: finds WHERE the incremental edge-weight cache goes stale in a real MCMC.
 *
 * At the START of every proposal it compares the live (incremental) weights against an independent
 * reference ConsensusWeights that is force-recomputed from the same tree. Any mismatch is charged
 * to whichever operator ran LAST -- so the report says which operator leaves the cache inconsistent,
 * and whether it does so after an accepted or a rejected proposal.
 *
 * The reference object is separate, so force-recomputing it never perturbs the run.
 */
@Description("Diagnostic wrapper that reports which operator leaves the shared edge weights stale.")
public class WeightAudit extends Operator {

    public Input<Operator> operatorInput = new Input<>("operator", "operator to wrap", Input.Validate.REQUIRED);
    public Input<ConsensusWeights> liveInput = new Input<>("live", "the weights the operators share", Input.Validate.REQUIRED);
    public Input<ConsensusWeights> refInput = new Input<>("ref", "independent reference weights", Input.Validate.REQUIRED);
    public Input<Tree> treeInput = new Input<>("tree", "tree", Input.Validate.REQUIRED);
    public Input<String> fileNameInput = new Input<>("fileName", "report file", "weightaudit.log");
    public Input<Integer> reportEveryInput = new Input<>("reportEvery", "rewrite report every N checks", 200000);
    public Input<Integer> burninInput = new Input<>("burnin", "ignore this many checks first", 100000);

    private static final List<WeightAudit> ALL = new ArrayList<>();
    private static final Map<String, long[]> STATS = new TreeMap<>();   // [checks, stale, staleAfterAccept, staleAfterReject]
    private static String lastOp = "(none)";
    private static boolean lastWasAccept = false;
    /** reject() reason from the previous proposal; -2 is MCMC's NEGATIVE_INFINITY "operation failed" path */
    private static int lastReason = 0;
    private static long nChecks = 0, totDiffEdges = 0, nStaleTot = 0;
    private static double worstAbs = 0;

    private Operator op;
    private ConsensusWeights live, ref;
    private Tree tree;

    @Override
    public void initAndValidate() {
        op = operatorInput.get(); live = liveInput.get(); ref = refInput.get(); tree = treeInput.get();
        synchronized (ALL) { ALL.add(this); }
    }

    private void check() {
        nChecks++;
        if (nChecks < burninInput.get()) return;
        ref.resyncWithoutClaimingUpdate();          // separate object: does not perturb the run
        boolean stale = false; int nDiff = 0; double maxAbs = 0;
        for (int k = 0; k < tree.getNodeCount(); k++) {
            if (tree.getNode(k).isRoot()) continue;
            double a = live.getEdgeWeights(k), b = ref.getEdgeWeights(k);
            double d = Math.abs(a - b);
            if (d > 1e-9 * Math.max(1, Math.abs(b))) { stale = true; nDiff++; if (d > maxAbs) maxAbs = d; }
        }
        synchronized (WeightAudit.class) {
            if (stale) { totDiffEdges += nDiff; if (maxAbs > worstAbs) worstAbs = maxAbs; nStaleTot++; }
        }
        long[] s = STATS.computeIfAbsent(lastOp, q -> new long[5]);
        s[0]++;
        // split the reject column: reason -2 is MCMC's "operation failed" path (the proposal
        // returned NEGATIVE_INFINITY, so restoreCalculationNodes() was SKIPPED); anything else
        // is an ordinary Metropolis rejection, where restore() did run. The two imply different
        // bugs -- a missing unwind in the operator vs. a broken store/restore snapshot.
        if (stale) { s[1]++; if (lastWasAccept) s[2]++; else if (lastReason == -2) s[3]++; else s[4]++; }

        // CRITICAL: resync the live cache after checking -- and do it WITHOUT setting
        // operatorUpdated, or the probe suppresses the very repair it is trying to measure. Without this, the first divergence is
        // never repaired, every later check trips, and the blame lands on whichever operator
        // happened to run last -- which is why an un-resynced audit reports ~100% for everything,
        // including operators that only move node heights. Resyncing means a mismatch at the next
        // check is attributable to exactly the one operator that ran in between.
        live.resyncWithoutClaimingUpdate();

        if (nChecks % reportEveryInput.get() == 0) report();
    }

    private static void report() {
        try (PrintWriter out = new PrintWriter(new FileWriter(ALL.get(0).fileNameInput.get()))) {
            out.printf("# cache RESYNCED after every check, so each row is attributable to that operator alone%n");
            out.printf("# after %d checks; mean differing edges per stale check = %.1f, worst |live-ref| = %.6f%n",
                    nChecks, (double) totDiffEdges / Math.max(1, nStaleTot), worstAbs);
            out.printf("%-46s %10s %10s %8s %10s %10s %10s%n",
                    "previous operator", "checks", "stale", "%", "afterAccept", "afterBail", "afterMHrej");
            for (Map.Entry<String, long[]> e : STATS.entrySet()) {
                long[] s = e.getValue();
                out.printf("%-46s %10d %10d %7.2f%% %10d %10d %10d%n",
                        e.getKey(), s[0], s[1], 100.0 * s[1] / Math.max(1, s[0]), s[2], s[3], s[4]);
            }
        } catch (Exception e) { System.err.println("WeightAudit: " + e.getMessage()); }
    }

    @Override
    public double proposal() {
        check();                                    // state left by the PREVIOUS operator
        lastOp = op.getID() == null ? op.getClass().getSimpleName() : op.getID();
        return op.proposal();
    }

    @Override public void accept() { lastWasAccept = true; lastReason = 0; op.accept(); super.accept(); }
    @Override public void reject(final int reason) { lastWasAccept = false; lastReason = reason; op.reject(reason); super.reject(reason); }

    @Override public void setOperatorSchedule(final OperatorSchedule s) { super.setOperatorSchedule(s); op.setOperatorSchedule(s); }
    @Override public List<StateNode> listStateNodes() { return op.listStateNodes(); }
    @Override public void optimize(final double logAlpha) { op.optimize(logAlpha); }
    @Override public double getCoercableParameterValue() { return op.getCoercableParameterValue(); }
    @Override public void setCoercableParameterValue(final double v) { op.setCoercableParameterValue(v); }
    @Override public String getPerformanceSuggestion() { return op.getPerformanceSuggestion(); }
    @Override public boolean requiresStateInitialisation() { return op.requiresStateInitialisation(); }
    @Override public String getName() { return "WeightAudit(" + op.getID() + ")"; }
}
