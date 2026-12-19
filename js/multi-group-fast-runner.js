import { runPairwiseZTest } from "./fast-ztest.js?v=20261219-fast-eb";
import { buildDirectionMatrix } from "./intersections.js";

export function runMultiGroupFastAnalysis({
  geneNames,
  vectorsMap,
  groups,
  contrasts,
  parameters,
  inputGeneCount = geneNames.length
}) {
  const startedAt = performance.now();
  const byGroupId = new Map(groups.map((group) => [group.id, group]));
  const contrastResults = [];
  const isLegacyZTest = parameters?.fastMethod === "ztest";

  for (const contrast of contrasts) {
    const numerator = byGroupId.get(contrast.numeratorId);
    const denominator = byGroupId.get(contrast.denominatorId);

    if (!numerator || !denominator) {
      throw new Error(`Contrast ${contrast.label} refers to a missing group.`);
    }

    const result = runPairwiseZTest({
      geneNames,
      vectorsMap,
      numeratorSamples: numerator.samples,
      denominatorSamples: denominator.samples,
      parameters,
      inputGeneCount
    });

    contrastResults.push({
      ...contrast,
      rows: result.resultRows,
      summary: {
        ...result.summary,
        numerator_samples: numerator.samples.length,
        denominator_samples: denominator.samples.length
      }
    });
  }

  const methodTitle = isLegacyZTest
    ? "Pairwise Z-test (legacy log2CPM)"
    : "Moderated t-test (Empirical Bayes + Median-of-Ratios)";

  return {
    mode: "multi_group",
    engine: "javascript",
    groups,
    contrasts: contrastResults,
    globalResult: null,
    directionMatrix: buildDirectionMatrix(contrastResults),
    groupSummaries: groups.map((group) => ({
      id: group.id,
      label: group.label,
      samples: group.samples.length
    })),
    normalizedCsv: "",
    normalizedBoxplot: null,
    plotData: {},
    sizeFactors: null,
    runtimeSummary: { channelType: `Native JavaScript: ${methodTitle}` },
    summary: {
      input_genes: inputGeneCount,
      contrast_count: contrastResults.length,
      fast_algorithm: isLegacyZTest ? "ztest" : "moderated_t",
      execution_time_seconds: (performance.now() - startedAt) / 1000
    },
    analysisLog: [
      "[JS FAST SCREENING REPORT]",
      `Algorithm: ${methodTitle}.`,
      `Contrasts: ${contrastResults.length}`,
      parameters.preFiltering
        ? `Pre-filtering: minimum total count ${parameters.minimumCount} applied.`
        : "Pre-filtering: disabled; all input genes tested.",
      "Benjamini-Hochberg FDR adjustment is applied separately within each pairwise comparison.",
      "No global/omnibus test is performed by the fast screening engine."
    ].join("\n")
  };
}
