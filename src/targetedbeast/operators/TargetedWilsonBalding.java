
package targetedbeast.operators;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.operator.TreeOperator;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.inference.util.InputUtil;
import beast.base.util.Randomizer;
import targetedbeast.edgeweights.EdgeWeights;
import targetedbeast.edgeweights.FelsensteinWeights;

/**
 * WILSON, I. J. and D. J. BALDING, 1998 Genealogical inference from
 * microsatellite data. Genetics 150:499-51
 * http://www.genetics.org/cgi/ijlink?linkType=ABST&journalCode=genetics&resid=150/1/499
 */
@Description("Implements the unweighted Wilson-Balding branch swapping move. "
		+ "This move is similar to one proposed by WILSON and BALDING 1998  "
		+ "and involves removing a subtree and re-attaching it on a new parent branch. "
		+ "See <a href='http://www.genetics.org/cgi/content/full/161/3/1307/F1'>picture</a>.")
public class TargetedWilsonBalding extends TreeOperator {

    public Input<EdgeWeights> edgeWeightsInput = new Input<>("edgeWeights", "input of weights to be used for targetedn tree operations");

    public Input<Double> mutationLimitInput = new Input<>("mutationLimit", "Input of the number of mutations to be used as a limit", 15.0);
	
    public Input<Boolean> useRepeatedMutationsInput = new Input<>("useRepeatedMutations", "flag to indicate if repeated mutations should be used as weights for operations", false);
    
    public Input<Boolean> useEdgeLengthInput = new Input<>("useEdgeLength", "if true, it uses the relative edge lengths for operations", false);

    public Input<Boolean> excludeAncestorsInput = new Input<>("excludeAncestors",
            "if true (default) the moved node and all of its ancestors are dropped from the candidate set. "
            + "Ancestors are the only candidates whose subtree contains the moved node, so removing them "
            + "makes every remaining candidate's consensus free of it by construction and no pruned "
            + "'without node' pass is needed. If false, ancestors stay in the candidate set and the pruned "
            + "pass (updateByOperatorWithoutNode) is used to compute their weights with the moved node "
            + "excluded -- the pre-2.1.0 behaviour, and the only mode FelsensteinWeights supports.",
            true);

    
    double limit;
    
    EdgeWeights edgeWeights;
    boolean excludeAncestors;
    
    
    @Override
    public void initAndValidate() {
		limit = mutationLimitInput.get();
		edgeWeights = edgeWeightsInput.get();
		excludeAncestors = excludeAncestorsInput.get();
		rejectUnsupportedEdgeWeights(edgeWeights, excludeAncestors);
    }

	/**
	 * FelsensteinWeights is not supported by this operator.
	 * <p>
	 * Candidate selection here excludes the moved node and all of its ancestors, which makes every
	 * remaining candidate's subtree free of the moved node by construction. That is what allowed the
	 * pruned "without node" pass to be dropped. The consensus-based weights are correct under that
	 * rule, but FelsensteinWeights depends on the pruned pass for more than the candidate's own
	 * partials: it populates {@code outsidePartials} and sets {@code currentIgnoredNode}, which
	 * {@code getTargetWeightsInteger} then reads. Without the pass those are unset and it throws a
	 * NullPointerException deep in the likelihood core. Fail loudly at parse time instead.
	 */
	static void rejectUnsupportedEdgeWeights(final EdgeWeights edgeWeights, final boolean excludeAncestors) {
		if (excludeAncestors && edgeWeights instanceof FelsensteinWeights) {
			throw new IllegalArgumentException(
					"FelsensteinWeights cannot be used as the edgeWeights of a TargetedWilsonBalding operator "
					+ "with excludeAncestors=true: it needs the pruned 'without node' pass to populate its "
					+ "outsidePartials and currentIgnoredNode. Set excludeAncestors=\"false\", or use "
					+ "ConsensusWeights.");
		}
	}

    
    @Override
    public double proposal() {
		cacheDirtied = false;
		final double logHastingsRatio = useEdgeLengthInput.get()
				? LengthWeightedTreeProposal()
				: EdgeWeightsTreeProposal();
		return unwindIfBailed(logHastingsRatio);
    }

	/**
	 * True once this proposal has called {@code prestore()} + an update on the shared edge-weight
	 * cache, so a bail-out still has to undo it.
	 */
	private boolean cacheDirtied = false;

	/**
	 * Undo the cache update when a proposal ends up rejected-by-construction.
	 * <p>
	 * A proposal can reach -infinity two ways: an explicit {@code return}, or arithmetic --
	 * {@code Math.log(w / total)} is -infinity whenever {@code w} is zero (a zero-length branch or a
	 * zero-weight edge). Either way MCMC takes its "operation failed" branch, which calls
	 * {@code state.restore()} but calls {@code state.restoreCalculationNodes()} only when
	 * {@code !operator.requiresStateInitialisation()} -- and that defaults to true. So the tree is
	 * rolled back while the shared edge-weight cache keeps the post-move state, and every later
	 * operator reads stale weights. {@code reset()} puts the cache back to this proposal's
	 * {@code prestore()} snapshot, which matches the tree MCMC is about to restore.
	 */
	private double unwindIfBailed(final double logHastingsRatio) {
		// the negated form also catches NaN
		if (cacheDirtied && !(logHastingsRatio > Double.NEGATIVE_INFINITY) && edgeWeights != null) {
			edgeWeights.reset();
			cacheDirtied = false;
		}
		return logHastingsRatio;
	}


	/**
	 * Candidate set plus the weights for it, under whichever ancestor rule is configured.
	 * <p>
	 * excludeAncestors=true: drop i and all of its ancestors, then read the ordinary weights -- every
	 * remaining candidate's subtree is i-free, so the full-tree consensus is already correct.
	 * excludeAncestors=false: keep ancestors as candidates (dropping only i and its parent, as before)
	 * and run the pruned pass so their weights are computed with i removed. The pruned pass is wrapped
	 * in beginScratch()/endScratch() rather than prestore()/reset() so it cannot overwrite the
	 * store()/restore() snapshot that MCMC needs to roll the cache back on a rejection.
	 */
	private double[] candidateWeights(final Node i, final Node p, final List<Node> candidates) {
		if (excludeAncestors) {
			removeSelfAndAncestors(candidates, i);
			if (candidates.isEmpty()) return null;
			return edgeWeights.getTargetWeightsInteger(i.getNr(), nodeNrs(candidates));
		}
		final List<Integer> ancestorNrs = new ArrayList<>();
		for (Node a = i.getParent(); a != null; a = a.getParent())
			if (candidates.contains(a)) ancestorNrs.add(a.getNr());
		candidates.remove(p);
		candidates.remove(i);
		if (candidates.isEmpty()) return null;
		edgeWeights.beginScratch();
		edgeWeights.updateByOperatorWithoutNode(i.getNr(), ancestorNrs);
		final double[] w = edgeWeights.getTargetWeightsInteger(i.getNr(), nodeNrs(candidates));
		edgeWeights.endScratch();
		return w;
	}

	/** Node-number flavour of {@link #candidateWeights}, for the length-weighted path. */
	private double[] candidateWeightsNrs(final Node i, final Node p, final List<Integer> candidateNrs) {
		if (excludeAncestors) {
			removeSelfAndAncestorNrs(candidateNrs, i);
			if (candidateNrs.isEmpty()) return null;
			return edgeWeights.getTargetWeightsInteger(i.getNr(), candidateNrs);
		}
		final List<Integer> ancestorNrs = ancestorNrsAmong(candidateNrs, i);
		candidateNrs.remove(Integer.valueOf(p.getNr()));
		candidateNrs.remove(Integer.valueOf(i.getNr()));
		if (candidateNrs.isEmpty()) return null;
		edgeWeights.beginScratch();
		edgeWeights.updateByOperatorWithoutNode(i.getNr(), ancestorNrs);
		final double[] w = edgeWeights.getTargetWeightsInteger(i.getNr(), candidateNrs);
		edgeWeights.endScratch();
		return w;
	}

	/** Node numbers of i's ancestors that are present in the given candidate list. */
	private static List<Integer> ancestorNrsAmong(final List<Integer> candidateNrs, final Node i) {
		final List<Integer> ancestorNrs = new ArrayList<>();
		for (Node a = i.getParent(); a != null; a = a.getParent())
			if (candidateNrs.contains(a.getNr())) ancestorNrs.add(a.getNr());
		return ancestorNrs;
	}

	private static List<Integer> nodeNrs(final List<Node> nodes) {
		final List<Integer> nrs = new ArrayList<>(nodes.size());
		for (Node n : nodes) nrs.add(n.getNr());
		return nrs;
	}

	/**
	 * WARNING: Assumes strictly bifurcating beast.tree.
	 */
	/**
	 * override this for proposals,
	 *
	 * @return log of Hastings Ratio, or Double.NEGATIVE_INFINITY if proposal should
	 *         not be accepted *
	 */
	private double EdgeWeightsTreeProposal() {
        Tree tree = (Tree) InputUtil.get(treeInput, this);

        double logHastingsRatio = 0.0;

        // choose a random node avoiding root
        double totalMutations = 0;
    	for (int i = 0; i < tree.getNodeCount(); i++) {
			if (tree.getNode(i).isRoot())
				continue;			
			totalMutations += edgeWeights.getEdgeWeights(i);		
    	}
        double scaler = Randomizer.nextDouble() * totalMutations;
        int randomNode = -1;
        double currMuts = 0;
        for (int i = 0; i < tree.getNodeCount(); i++) {
			if (tree.getNode(i).isRoot())
				continue;   // must match the normalizer above, which excludes the root
        	currMuts +=  edgeWeights.getEdgeWeights(i);
			if (currMuts > scaler) {
				randomNode = i;
				break;
			}
        }

        logHastingsRatio -= Math.log(edgeWeights.getEdgeWeights(randomNode) / totalMutations);

		Node i = tree.getNode(randomNode);
		
		Node p = i.getParent();
		if (p.isRoot()) {
			return Double.NEGATIVE_INFINITY;
		}

		List<Node> coExistingNodes = getCoExistingLineages(i, tree);
		if (coExistingNodes.size() == 0) {
			return Double.NEGATIVE_INFINITY;
		}

		final Node CiP = getOtherChild(p, i);

		// Candidate set + weights under the configured ancestor rule (see candidateWeights).
		// Descendants of i need no handling either way: getCoExistingLineages keeps only v with
		// h(parent(v)) > h(i), and every descendant of i fails that.
		double[] distance = candidateWeights(i, p, coExistingNodes);
		if (distance == null) {
			return Double.NEGATIVE_INFINITY;
		}

        int siblingIdx = coExistingNodes.indexOf(CiP);
		if (siblingIdx < 0) {
			return Double.NEGATIVE_INFINITY;   // CiP must be a candidate, else the reverse cannot exist
		}
		distance[siblingIdx] = 0;


		double totalDistance = 0;
		for (int k = 0; k < coExistingNodes.size(); k++) {
			distance[k] = Math.pow(distance[k], 2);
			totalDistance += distance[k];				
		}
		
		Node j = tree.getRoot();
		double scaler2 = Randomizer.nextDouble() * totalDistance;
		double currDist = 0;
		int nodeNr = -1;
		for (int k = 0; k < coExistingNodes.size(); k++) {
			currDist += distance[k];
			if (currDist > scaler2) {				
				nodeNr = k;
				j = coExistingNodes.get(nodeNr);
				break;
			}
		}
		
		logHastingsRatio -= Math.log(distance[nodeNr] / totalDistance);
		// reverse target term is recomputed post-move below, on the ordinary (unpruned) consensus

		Node jP = j.getParent();

		// disallow moves that change the root.
		if (j.isRoot()) {
			return Double.NEGATIVE_INFINITY;
		}

		final int pnr = p.getNr();
		final int jPnr = jP.getNr();

		if (jPnr == pnr || j.getNr() == pnr || jPnr == i.getNr()) {
			return Double.NEGATIVE_INFINITY;
		}

		final Node PiP = p.getParent();

		double newMinAge = Math.max(i.getHeight(), j.getHeight());
		double newRange = jP.getHeight() - newMinAge;
		double newAge = newMinAge + (Randomizer.nextDouble() * newRange);
		double oldMinAge = Math.max(i.getHeight(), CiP.getHeight());
		double oldRange = PiP.getHeight() - oldMinAge;
		logHastingsRatio += Math.log(newRange / Math.abs(oldRange));
		
		p.setHeight(newAge);

		// remove p from PiP, add the other child of p to PiP, frees p
		replace(PiP, p, CiP);
		// add j as child to p, removing CiP as child of p
		replace(p, CiP, j);
		// then parent node of j to p
		replace(jP, j, p);

		// mark paths to common ancestor as changed
		Node mrca = getMRCA(PiP, p);
		mrca.makeDirty(3 - mrca.isDirty());
		
		// Build the reverse candidate set and check it BEFORE touching the weight cache.
		// This only needs the post-move topology, which is already in place. It must happen
		// here because BEAST does NOT call restoreCalculationNodes() when a proposal returns
		// NEGATIVE_INFINITY (MCMC only does so if !requiresStateInitialisation(), which
		// defaults to true) -- so a bail-out after prestore()/updateByOperator() would roll
		// the tree back while leaving the shared edge-weight cache in the post-move state.
		final Node newSib = getOtherChild(i.getParent(), i);
		final Node newP = i.getParent();
		final List<Node> revCo = getCoExistingLineages(i, tree);
		final List<Integer> revAncestorNrs = new ArrayList<>();
		if (excludeAncestors) {
			removeSelfAndAncestors(revCo, i);
		} else {
			for (Node a = i.getParent(); a != null; a = a.getParent())
				if (revCo.contains(a)) revAncestorNrs.add(a.getNr());
			revCo.remove(newP);
			revCo.remove(i);
		}
		final int cipIdx = revCo.indexOf(CiP);
		final int sibIdx = revCo.indexOf(newSib);
		if (cipIdx < 0 || sibIdx < 0)
			return Double.NEGATIVE_INFINITY;   // cache untouched, nothing to unwind

        edgeWeights.prestore();
        edgeWeights.updateByOperator();
        cacheDirtied = true;
        // recalculate hasting ratio
        // calculate tree length
        totalMutations = 0;
    	for (int k = 0; k < tree.getNodeCount(); k++) {
			if (tree.getNode(k).isRoot())
				continue;			
			totalMutations += edgeWeights.getEdgeWeights(k);	
    	}
    	
    	logHastingsRatio += Math.log(edgeWeights.getEdgeWeights(randomNode)/ totalMutations);
    	
        // Reverse target-selection probability: pick CiP as the regraft target in the post-move state.
        // Same rule as the forward, applied in state y -- the candidate set is rebuilt there because
        // i's ancestors differ (p, jP, ... instead of p, PiP, ...). No pruned pass: with ancestors
        // excluded, every candidate's consensus is already i-free.
        {
            double[] revDist;
            if (excludeAncestors) {
                revDist = edgeWeights.getTargetWeightsInteger(i.getNr(), nodeNrs(revCo));
            } else {
                edgeWeights.beginScratch();
                edgeWeights.updateByOperatorWithoutNode(i.getNr(), revAncestorNrs);
                revDist = edgeWeights.getTargetWeightsInteger(i.getNr(), nodeNrs(revCo));
                edgeWeights.endScratch();
            }
            double cipD = Math.pow(revDist[cipIdx], 2);
            revDist[sibIdx] = 0;
            double revTotal = 0;
            for (int k = 0; k < revCo.size(); k++) { revDist[k] = Math.pow(revDist[k], 2); revTotal += revDist[k]; }
            logHastingsRatio += Math.log(cipD / revTotal);
        }

        return logHastingsRatio;
	}

	
	private double LengthWeightedTreeProposal() {
        Tree tree = (Tree) InputUtil.get(treeInput, this);

        double logHastingsRatio = 0.0;

        // choose a random node avoiding root
        double totalLength = 0;
    	for (int i = 0; i < tree.getNodeCount(); i++) {
    		totalLength += tree.getNode(i).getLength();		
    	}
        double scaler = Randomizer.nextDouble() * totalLength;
        int randomNode = -1;
        double currLength = 0;
        for (int i = 0; i < tree.getNodeCount(); i++) {
        	currLength += tree.getNode(i).getLength();
			if (currLength > scaler) {
				randomNode = i;
				break;
			}
        }
                
        logHastingsRatio -= Math.log( tree.getNode(randomNode).getLength() / totalLength);
        totalLength -= tree.getNode(randomNode).getLength();
		
		Node i = tree.getNode(randomNode);
		
		Node p = i.getParent();
		if (p.isRoot()) {
			return Double.NEGATIVE_INFINITY;
		}

		double minHeight = i.getHeight();

		List<Integer> coExistingNodes = new ArrayList<>();
		for (int k = 0; k < tree.getNodeCount(); k++) {
			if (tree.getNode(k).isRoot())
				continue;

			if (tree.getNode(k).getParent().getHeight() > minHeight)
				coExistingNodes.add(k);
		}
		if (coExistingNodes.size() == 0) {
			return Double.NEGATIVE_INFINITY;
		}

		final Node CiP = getOtherChild(p, i);

		// Candidate set + weights under the configured ancestor rule (see candidateWeights).
		double[] distance = candidateWeightsNrs(i, p, coExistingNodes);
		if (distance == null) {
			return Double.NEGATIVE_INFINITY;
		}

		int siblingIdx = coExistingNodes.indexOf(CiP.getNr());
		if (siblingIdx < 0) {
			return Double.NEGATIVE_INFINITY;
		}
		distance[siblingIdx] = 0;
		
		
		double totalDistance = 0;
		for (int k = 0; k < coExistingNodes.size(); k++) {
			distance[k] = Math.pow(distance[k], 2);
			totalDistance += distance[k];				
		}
		
		Node j = tree.getRoot();
		double scaler2 = Randomizer.nextDouble() * totalDistance;
		double currDist = 0;
		int nodeNr = -1;
		for (int k = 0; k < coExistingNodes.size(); k++) {
			currDist += distance[k];
			if (currDist > scaler2) {				
				nodeNr = k;
				j = treeInput.get().getNode(coExistingNodes.get(nodeNr));
				break;
			}
		}
		
		logHastingsRatio -= Math.log(distance[nodeNr] / totalDistance);
		// reverse target term is recomputed post-move below, on the ordinary (unpruned) consensus

		Node jP = j.getParent();

		// disallow moves that change the root.
		if (j.isRoot()) {
			return Double.NEGATIVE_INFINITY;
		}

		final int pnr = p.getNr();
		final int jPnr = jP.getNr();

		if (jPnr == pnr || j.getNr() == pnr || jPnr == i.getNr()) {
			return Double.NEGATIVE_INFINITY;
		}

		final Node PiP = p.getParent();

		double newMinAge = Math.max(i.getHeight(), j.getHeight());
		double newRange = jP.getHeight() - newMinAge;
		double newAge = newMinAge + (Randomizer.nextDouble() * newRange);
		double oldMinAge = Math.max(i.getHeight(), CiP.getHeight());
		double oldRange = PiP.getHeight() - oldMinAge;
		logHastingsRatio += Math.log(newRange / Math.abs(oldRange));
		
		p.setHeight(newAge);

		// remove p from PiP, add the other child of p to PiP, frees p
		replace(PiP, p, CiP);
		// add j as child to p, removing CiP as child of p
		replace(p, CiP, j);
		// then parent node of j to p
		replace(jP, j, p);

		// mark paths to common ancestor as changed
		Node mrca = getMRCA(PiP, p);
		mrca.makeDirty(3 - mrca.isDirty());

		// Reverse candidate set and guard, evaluated BEFORE the cache is touched -- see the
		// matching comment in EdgeWeightsTreeProposal(): a NEGATIVE_INFINITY return after
		// prestore()/updateByOperator() leaves the shared cache stale, because MCMC skips
		// restoreCalculationNodes() on that branch.
		final Node newSib = getOtherChild(i.getParent(), i);
		final double revMinHeight = i.getHeight();
		final List<Integer> revCo = new ArrayList<>();
		for (int k = 0; k < tree.getNodeCount(); k++) {
			if (tree.getNode(k).isRoot()) continue;
			if (tree.getNode(k).getParent().getHeight() > revMinHeight) revCo.add(k);
		}
		final List<Integer> revAncestorNrs = new ArrayList<>();
		if (excludeAncestors) {
			removeSelfAndAncestorNrs(revCo, i);
		} else {
			revAncestorNrs.addAll(ancestorNrsAmong(revCo, i));
			revCo.remove(Integer.valueOf(i.getParent().getNr()));
			revCo.remove(Integer.valueOf(i.getNr()));
		}
		final int cipIdx = revCo.indexOf(CiP.getNr());
		final int sibIdx = revCo.indexOf(newSib.getNr());
		if (cipIdx < 0 || sibIdx < 0)
			return Double.NEGATIVE_INFINITY;   // cache untouched, nothing to unwind

		edgeWeights.prestore();
		edgeWeights.updateByOperator();
		cacheDirtied = true;


		totalLength += i.getLength();
    	
    	logHastingsRatio += Math.log(i.getLength()/ totalLength);
    	
        
		// Reverse target-selection probability: pick CiP as the regraft target in the post-move state.
		// Same rule as the forward, rebuilt in state y; no pruned pass needed.
		{
			double[] revDist;
			if (excludeAncestors) {
				revDist = edgeWeights.getTargetWeightsInteger(i.getNr(), revCo);
			} else {
				edgeWeights.beginScratch();
				edgeWeights.updateByOperatorWithoutNode(i.getNr(), revAncestorNrs);
				revDist = edgeWeights.getTargetWeightsInteger(i.getNr(), revCo);
				edgeWeights.endScratch();
			}
			double cipD = Math.pow(revDist[cipIdx], 2);
			revDist[sibIdx] = 0;
			double revTotal = 0;
			for (int k = 0; k < revCo.size(); k++) { revDist[k] = Math.pow(revDist[k], 2); revTotal += revDist[k]; }
			logHastingsRatio += Math.log(cipD / revTotal);
		}

		return logHastingsRatio;
	}

	/**
	 * Remove {@code i} and every ancestor of {@code i} from a candidate list of Nodes.
	 *
	 * Ancestors are the only candidates whose subtree contains {@code i}, so removing them is what
	 * makes the pruned-consensus recomputation unnecessary: every surviving candidate's consensus is
	 * already free of {@code i} and is unchanged by the move. Descendants never appear in the list to
	 * begin with, because a candidate must satisfy h(parent) > h(i). This also removes the parent of
	 * {@code i}, which was previously deleted by hand.
	 */
	private void removeSelfAndAncestors(List<Node> candidates, Node i) {
		java.util.Set<Node> drop = new java.util.HashSet<>();
		drop.add(i);
		for (Node a = i.getParent(); a != null; a = a.getParent()) drop.add(a);
		candidates.removeAll(drop);
	}

	/** Node-number flavour of {@link #removeSelfAndAncestors}, for the length-weighted path. */
	private void removeSelfAndAncestorNrs(List<Integer> candidateNrs, Node i) {
		java.util.Set<Integer> drop = new java.util.HashSet<>();
		drop.add(i.getNr());
		for (Node a = i.getParent(); a != null; a = a.getParent()) drop.add(a.getNr());
		candidateNrs.removeAll(drop);
	}


	
////	@Override
//	public double proposal2() {
//        Tree tree = (Tree) InputUtil.get(treeInput, this);
//        
//        double[] weights = getWeights();
//        
////        System.out.println(((ConsensusWeights) edgeWeights).getTree() + ";");
//
//        double logHastingsRatio = 0.0;
////        System.out.println(tree + ";");
//
//        // choose a random node avoiding root
//        double totalMutations = 0;
//    	for (int i = 0; i < tree.getNodeCount(); i++) {
//			if (tree.getNode(i).isRoot())
//				continue;			
//			totalMutations += weights[i];		
//    	}
//    	
//        double scaler = Randomizer.nextDouble() * totalMutations;
//        int randomNode = -1;
//        double currMuts = 0;
//        for (int i = 0; i < tree.getNodeCount(); i++) {
//        	currMuts +=  weights[i];
//			if (currMuts > scaler) {
//				randomNode = i;
//				break;
//			}
//        }
//                
//        logHastingsRatio -= Math.log(weights[randomNode] / totalMutations);
////        System.out.println(totalMutations + " " + logHastingsRatio);
//
//		
//		Node i = tree.getNode(randomNode);
//		
//		Node p = i.getParent();
//		if (p.isRoot()) {
//			return Double.NEGATIVE_INFINITY;
//		}
//
//		double minHeight = i.getHeight();
//
//		List<Integer> coExistingNodes = new ArrayList<>();
//		for (int k = 0; k < tree.getNodeCount(); k++) {
//			if (tree.getNode(k).isRoot())
//				continue;
//
//			if (tree.getNode(k).getParent().getHeight() > minHeight)
//				coExistingNodes.add(k);
//		}
//		if (coExistingNodes.size() == 0) {
//			return Double.NEGATIVE_INFINITY;
//		}
//
//		final Node CiP = getOtherChild(p, i);
//
//		// get all nodes in target that are ancestors to p
//		List<Integer> ancestors = new ArrayList<>();
//		// make a copy of p
//		Node ancestor = i.getParent();
//		while (ancestor != null) {
//			// check if p is in the target
//			if (coExistingNodes.contains(ancestor.getNr())) {
//				ancestors.add(ancestor.getNr());
//			}
//			ancestor = ancestor.getParent();
//		}
//
//		// calculate the consensus sequences without the node i
//		edgeWeights.prestore();
//		edgeWeights.updateByOperatorWithoutNode(i.getNr(), ancestors);
//
//		// remove p as potential targets
//		coExistingNodes.remove(coExistingNodes.indexOf(p.getNr()));
//		coExistingNodes.remove(coExistingNodes.indexOf(i.getNr()));
////		coExistingNodes.remove(coExistingNodes.indexOf(CiP.getNr()));
//
//		double[] distance = edgeWeights.getTargetWeightsInteger(i.getNr(), coExistingNodes);
//		
//		double siblingDistance = distance[coExistingNodes.indexOf(CiP.getNr())];
//		siblingDistance *= siblingDistance;
//		distance[coExistingNodes.indexOf(CiP.getNr())] = 0;
//		
//		
//		double totalDistance = 0;
//		for (int k = 0; k < coExistingNodes.size(); k++) {
//			distance[k] *= distance[k]; // square the dist
//			totalDistance += distance[k];				
//		}
//		
//		
//		
//		Node j = tree.getRoot();
//		double scaler2 = Randomizer.nextDouble() * totalDistance;
//		double currDist = 0;
//		int nodeNr = -1;
//		for (int k = 0; k < coExistingNodes.size(); k++) {
//			currDist += distance[k];
//			if (currDist > scaler2) {				
//				nodeNr = k;
//				j = treeInput.get().getNode(coExistingNodes.get(nodeNr));
//				break;
//			}
//		}
//		
//		
//
//		logHastingsRatio -= Math.log(distance[nodeNr] / totalDistance);
////		System.out.println("hr2: " + logHastingsRatio);
//		logHastingsRatio += Math.log(siblingDistance / (totalDistance + siblingDistance - distance[nodeNr]));
////		System.out.println("hr3: " + logHastingsRatio);
//		
//		
//		double diff = 1/distance[nodeNr] - 1/siblingDistance;
//
//		
////      System.out.println("hr3: " + logHastingsRatio);
//      
////      System.out.println(Arrays.toString(distance));
////      System.out.println(nodeNr + " " + coExistingNodes.indexOf(CiP.getNr()));
//
//		      
//      
//		edgeWeights.reset();
//
//		Node jP = j.getParent();
//
//		// disallow moves that change the root.
//		if (j.isRoot()) {
//			return Double.NEGATIVE_INFINITY;
//		}
//
//		final int pnr = p.getNr();
//		final int jPnr = jP.getNr();
//
//		if (jPnr == pnr || j.getNr() == pnr || jPnr == i.getNr()) {
//			return Double.NEGATIVE_INFINITY;
//		}
//
//		final Node PiP = p.getParent();
//
//		double newMinAge = Math.max(i.getHeight(), j.getHeight());
//		double newRange = jP.getHeight() - newMinAge;
//		double newAge = newMinAge + (Randomizer.nextDouble() * newRange);
//		double oldMinAge = Math.max(i.getHeight(), CiP.getHeight());
//		double oldRange = PiP.getHeight() - oldMinAge;
//		logHastingsRatio += Math.log(newRange / Math.abs(oldRange));
//		
////		System.out.println("hr4: " + logHastingsRatio);
//
//		p.setHeight(newAge);
////		System.out.println(i.getLength());
////
////    	System.out.println(tree +";");
//
//		// remove p from PiP, add the other child of p to PiP, frees p
//		replace(PiP, p, CiP);
//		// add j as child to p, removing CiP as child of p
//		replace(p, CiP, j);
//		// then parent node of j to p
//		replace(jP, j, p);
//
//		// mark paths to common ancestor as changed
//		Node iup = PiP;
//		Node jup = p;
//		while (iup != jup) {
//			if (iup.getHeight() < jup.getHeight()) {
//				assert !iup.isRoot();
//				iup = iup.getParent();
//			} else {
//				assert !jup.isRoot();
//				jup = jup.getParent();
//			}
//		}
//		jup.makeDirty(3 - jup.isDirty());
//		
//		
//        edgeWeights.prestore();
//        edgeWeights.updateByOperator();
//        
//        weights = getWeights();
//        // recalculate hasting ratio
//        // calculate tree length
//        totalMutations = 0;
//    	for (int k = 0; k < tree.getNodeCount(); k++) {
//			if (tree.getNode(k).isRoot())
//				continue;			
//			totalMutations += weights[k];	
//    	}
//    	
//    	logHastingsRatio += Math.log(weights[randomNode]/ totalMutations);
//    	    	
//        return logHastingsRatio;
//	}
//
//
//	
////	@Override
////	public void accept() {
////		accepted.add(lastNode);
////		acceptedKids.add(lastNoKids);
//////		System.out.println("A  " + (posteriorInput.get().calculateLogP()-postBefore) + " " + (accepted.size()/(0.0 + accepted.size() + rejected.size())) + " " + lastNode );
//////		System.out.println();
//////		System.out.println(treeBefore +";");
//////		System.out.println(treeAfter +";");
////	}
////	
////	@Override
////	public void reject(int reason) {
////		rejected.add(lastNode);
////		rejectedKids.add(lastNoKids);
//////		System.out.println(reason + " " + (posteriorInput.get().calculateLogP()-postBefore) + " " + (accepted.size()/(0.0 + accepted.size() + rejected.size())) + " " + lastNode );
////
////	}
//	
//
//	double[] getWeights() {
//		double[] sumMuts = new double[edgeWeights.getNodeConsensus(0).length / 4]; 
//		for (int i = 0; i < treeInput.get().getNodeCount(); i++) {
//			Node n = treeInput.get().getNode(i);
//			if (treeInput.get().getNode(i).isRoot())
//				continue;
//			
//			byte[] parentSeq = edgeWeights.getNodeConsensus(n.getParent().getNr());
//			byte[] seq = edgeWeights.getNodeConsensus(n.getNr());
//			
//			for (int j = 0; j < seq.length; j++) {
//				if (seq[j]!=1) {
//					sumMuts[j/4] += Math.abs(parentSeq[j] - seq[j]);					
//				}			
//			}		
//		}
//		
//		double sums = 0;
//		for (int j = 0; j < sumMuts.length; j++) {
//			sumMuts[j]= Math.max(sumMuts[j]/12-1, 0.1);
//			sums += sumMuts[j];
//		}		
//		
//		double[] weights = new double[treeInput.get().getNodeCount()];
//		// calculate the weights for each edge based on the number of dublicate mutations
//		
//		for (int i = 0; i < treeInput.get().getNodeCount(); i++) {
//			Node n = treeInput.get().getNode(i);
//			if (treeInput.get().getNode(i).isRoot())
//				continue;
//			
//			byte[] parentSeq = edgeWeights.getNodeConsensus(n.getParent().getNr());
//			byte[] seq = edgeWeights.getNodeConsensus(n.getNr());
////			byte[] otherSeq = edgeWeights.getNodeConsensus(getOtherChild(n.getParent(), n).getNr());
//			weights[i] = 0.1;
//			for (int j = 0; j < seq.length; j++) {
//				if (sumMuts[j/4]>=1) {
//					weights[i] += Math.abs(parentSeq[j] - seq[j]);
//				}			
//				
//			}		
//				
//		}
////		System.out.println(treeInput.get() + ";");
//		
////		System.exit(0);
//		return weights;
//	}
	
	/**
	 * Returns all nodes in the given tree whose parent's height exceeds the given node's height,
	 * excluding the root node.
	 *
	 * @param node the reference node whose height is used for comparison
	 * @param tree the tree containing the nodes to be filtered
	 */
	private List<Node> getCoExistingLineages(Node node, Tree tree) {
		return Arrays.stream(tree.getNodesAsArray())
			.filter(n -> !n.isRoot())
			.filter(n -> n.getParent().getHeight() > node.getHeight())
			.collect(Collectors.toList());
	}

	/**
	 * Finds the Most Recent Common Ancestor (MRCA) of two nodes in a tree.
	 *
	 * @param a the first node
	 * @param b the second node
	 * @return the node representing the MRCA of nodes a and b
	 */
	private Node getMRCA(Node a, Node b) {
		Node iup = a;
		Node jup = b;
		while (iup != jup) {
			if (iup.getHeight() < jup.getHeight()) {
				assert !iup.isRoot();
				iup = iup.getParent();
			} else {
				assert !jup.isRoot();
				jup = jup.getParent();
			}
		}
		return jup;
	}

	@Override
	public void replace(final Node node, final Node child, final Node replacement) {
		node.removeChild(child);
		node.addChild(replacement);
		node.makeDirty(2);
		replacement.makeDirty(2);
	}


} // class WilsonBalding
