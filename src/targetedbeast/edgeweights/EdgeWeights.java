package targetedbeast.edgeweights;

import java.util.List;

import beast.base.core.Description;
import beast.base.evolution.tree.Node;

@Description("Interface for weights to be used to use weighted tree operations")
public interface EdgeWeights {
	
	
//	void updateWeights ();

    void updateByOperator();

	void updateByOperatorWithoutNode(int ignore, List<Integer> nodes);
	
	// byte[] getNodeConsensus(int NodeNo);

	
	void fakeUpdateByOperator();

	void prestore();

	void reset();

	/**
	 * Begin a temporary "scratch" computation (a pruned {@link #updateByOperatorWithoutNode} pass whose
	 * result is read and then thrown away), saving the current active buffers so {@link #endScratch()}
	 * can put them back.
	 * <p>
	 * This exists so a scratch pass does NOT go through {@link #prestore()}. prestore() writes the same
	 * snapshot that BEAST's store()/restore() uses, so a scratch pass run after the operator's own
	 * cache update would overwrite the pre-move snapshot with the post-move state -- and an ordinary
	 * Metropolis rejection would then "restore" the cache to the post-move weights while the tree went
	 * back to the pre-move topology.
	 * <p>
	 * The default delegates to prestore()/reset() so implementations that do not keep a separate buffer
	 * behave exactly as before; implementations used with nested scratch passes should override.
	 */
	default void beginScratch() { prestore(); }

	/** Undo a {@link #beginScratch()} pass, restoring the active buffers it saved. */
	default void endScratch() { reset(); }

	/**
	 * Get the edge weights for a node for operations
	 * 
	 * @param nodeNr
	 * @return
	 */
	double getEdgeWeights(int nodeNr);
	
	/**
	 * Get the distance from one node to a list of nodes
	 * @param fromNodeNr
	 * @param toNodeNrs
	 * @return
	 */
	double[] getTargetWeights(int fromNodeNr, List<Node> toNodeNrs);

	default double[] getTargetWeights(int fromNodeNr, List<Node> toNodeNrs, double toHeight) {
        return getTargetWeights(fromNodeNr, toNodeNrs);
    }

	default double[] getTargetWeights(int fromNodeNr, List<Node> toNodeNrs, List<Double> toHeights) {
        return getTargetWeights(fromNodeNr, toNodeNrs);
    }
	
	/**
	 * Get the distance from one node to a list of nodes
	 * 
	 * @param fromNodeNr
	 * @param toNodeNrs
	 * @return
	 */
	double[] getTargetWeightsInteger(int fromNodeNr, List<Integer> toNodeNrs);

	default double[] getTargetWeightsInteger(int fromNodeNr, List<Integer> toNodeNrs, double toHeight) {
        return getTargetWeightsInteger(fromNodeNr, toNodeNrs);
    }

	default double[] getTargetWeightsInteger(int fromNodeNr, List<Integer> toNodeNrs, List<Double> toHeights) {
        return getTargetWeightsInteger(fromNodeNr, toNodeNrs);
    }

	double minEdgeWeight();

}
