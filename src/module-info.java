open module targetedbeast {
    requires beast.pkgmgmt;
    requires beast.base;
    requires static beast.fx;
    requires static java.desktop;
    requires colt;
    requires commons.math3;

    exports targetedbeast.alignment;
    exports targetedbeast.altoperators;
    exports targetedbeast.coalescent;
    exports targetedbeast.edgeweights;
    exports targetedbeast.util;
    exports targetedbeast.annotator;
    exports targetedbeast.init;
    exports targetedbeast.likelihood;
    exports targetedbeast.logger;
    exports targetedbeast.operators;
    exports targetedbeast.operatorschedule;

    provides beast.base.core.BEASTInterface with
        targetedbeast.edgeweights.ConsensusWeights,
        targetedbeast.edgeweights.PCAWeights,
        targetedbeast.edgeweights.FelsensteinWeights,
        targetedbeast.edgeweights.CombinedEdgeWeights,
        targetedbeast.init.ensureNoZeroEdgeLength,
        targetedbeast.likelihood.SlowTreeLikelihood,
        targetedbeast.likelihood.RapidTreeLikelihood,
        targetedbeast.logger.CladeLogger,
        targetedbeast.logger.FitchMutationTreeLogger,
        targetedbeast.alignment.ConsensusAlignment,
        targetedbeast.alignment.RapidAlignment,
        targetedbeast.coalescent.RapidTreeIntervals,
        targetedbeast.operators.AdaptableOperatorSampler,
        targetedbeast.operators.IntervalScaleOperator,
        targetedbeast.operators.BactrianIntervalScaleOperator,
        targetedbeast.operators.IntervalRateCoScaler,
        targetedbeast.operators.HeightBasedNodeRandomizer,
        targetedbeast.operators.WeightBasedNodeRandomizer,
        targetedbeast.operators.RangeSlide,
        targetedbeast.operators.TargetedWilsonBalding,
        targetedbeast.operators.TargetedWilsonBaldingRates,
        targetedbeast.operators.WeightedWideOperator,
        targetedbeast.operatorschedule.TargetedOperatorSchedule;
}
