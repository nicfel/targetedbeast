package targetedbeast.operators;

import beast.base.core.Description;
import beast.base.core.Input;
import targetedbeast.likelihood.RapidTreeLikelihood;

/**
 * BEAST's adaptable operator sampler with a cap on the number of moves. In BEAST 2.7 this class was a copy of
 * the core class with these two inputs added; it now extends the typed core class.
 */
@Description("The adaptable operator sampler of BEAST, which stops proposing after a given number of moves")
public class AdaptableOperatorSampler extends beast.base.spec.evolution.operator.AdaptableOperatorSampler {

    final public Input<Integer> maxMovesInput = new Input<>("maxMoves", "number of operator calls after which every proposal is rejected (default: no limit)", Integer.MAX_VALUE);

    public Input<RapidTreeLikelihood> rapidTreeLikelihoodInput = new Input<>("rapidTreeLikelihood", "The likelihood to be used for the tree proposal. Not used.");

    int count = 0;

    @Override
    public double proposal() {
        if (count > maxMovesInput.get())
            return Double.NEGATIVE_INFINITY;
        count++;
        if (count > maxMovesInput.get()) {
            System.err.println("!!!!!!!!!!!!!!!!!!!");
            System.err.println(getID() + ": maxMoves reached");
            System.err.println("!!!!!!!!!!!!!!!!!!!");
        }
        return super.proposal();
    }
}
