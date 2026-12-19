import { classifyDirection } from "./utils.js";

function sampleId(sample) {
  return sample.sample_id || sample.SRA || sample.sample || sample.id;
}

export function errorFunction(x) {
  const a1 = 0.254829592;
  const a2 = -0.284496736;
  const a3 = 1.421413741;
  const a4 = -1.453152027;
  const a5 = 1.061405429;
  const p = 0.3275911;
  const sign = x < 0 ? -1 : 1;
  const absX = Math.abs(x);
  const t = 1.0 / (1.0 + p * absX);
  const y = 1.0 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * Math.exp(-absX * absX);
  return sign * y;
}

export function calculateLibrarySizes(sampleIds, vectorsMap) {
  const librarySizes = {};

  for (const id of sampleIds) {
    const vector = vectorsMap.get(id) || [];
    let sum = 0;
    for (let index = 0; index < vector.length; index += 1) {
      sum += vector[index];
    }
    librarySizes[id] = sum;
  }

  return librarySizes;
}

function adjustPValuesBenjaminiHochberg(rows) {
  const validTests = rows.filter((row) => row.direction !== "Filtered / NA");
  const totalTests = validTests.length;

  if (totalTests === 0) {
    return totalTests;
  }

  const sortedList = validTests.map((row) => ({ row }));
  sortedList.sort((a, b) => a.row.pvalue - b.row.pvalue);

  let minFdr = 1.0;
  for (let index = totalTests - 1; index >= 0; index -= 1) {
    const rank = index + 1;
    const fdrValue = (sortedList[index].row.pvalue * totalTests) / rank;
    minFdr = Math.min(minFdr, fdrValue);
    sortedList[index].row.padj = Math.max(sortedList[index].row.pvalue, minFdr);
  }

  return totalTests;
}

// -----------------------------------------------------------------------------
// 特殊関数（digamma / trigamma / lgamma / Student-t 両側p値）
// -----------------------------------------------------------------------------
function medianSorted(sortedArr) {
  const n = sortedArr.length;
  if (n === 0) return NaN;
  const mid = Math.floor(n / 2);
  return n % 2 === 1 ? sortedArr[mid] : 0.5 * (sortedArr[mid - 1] + sortedArr[mid]);
}

function medianOf(arr) {
  if (!arr.length) return NaN;
  const copy = Float64Array.from(arr);
  copy.sort();
  return medianSorted(copy);
}

function digamma(x) {
  let v = x;
  let res = 0;
  while (v < 7) {
    res -= 1 / v;
    v += 1;
  }
  const inv = 1 / v;
  const inv2 = inv * inv;
  return res + Math.log(v) - 0.5 * inv - inv2 * (1 / 12 - inv2 * (1 / 120 - inv2 / 252));
}

function trigamma(x) {
  let v = x;
  let res = 0;
  while (v < 7) {
    res += 1 / (v * v);
    v += 1;
  }
  const inv = 1 / v;
  const inv2 = inv * inv;
  return res + inv + 0.5 * inv2 + (inv * inv2) * (1 / 6 - inv2 * (1 / 30 - inv2 * (1 / 42 - inv2 / 30)));
}

function solveHalfD0FromTrigamma(target) {
  if (!(target > 1e-8)) return Infinity;
  let lo = 1e-4;
  let hi = 1e5;
  if (trigamma(lo) <= target) return lo;
  if (trigamma(hi) >= target) return Infinity;
  for (let iter = 0; iter < 55; iter += 1) {
    const mid = 0.5 * (lo + hi);
    if (trigamma(mid) > target) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return 0.5 * (lo + hi);
}

function logGamma(z) {
  const coef = [
    76.18009172947146,
    -86.50532032941677,
    24.01409824083091,
    -1.231739572450155,
    0.1208650973866179e-2,
    -0.5395239384953e-5
  ];
  let x = z;
  let y = z;
  let tmp = x + 5.5;
  tmp -= (x + 0.5) * Math.log(tmp);
  let ser = 1.000000000190015;
  for (let j = 0; j < 6; j += 1) {
    y += 1;
    ser += coef[j] / y;
  }
  return -tmp + Math.log(2.5066282746310005 * ser / x);
}

function betacf(a, b, x) {
  const MAXIT = 200;
  const EPS = 3e-12;
  const FPMIN = 1e-300;
  const qab = a + b;
  const qap = a + 1;
  const qam = a - 1;
  let c = 1;
  let d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;

  for (let m = 1; m <= MAXIT; m += 1) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    h *= d * c;

    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

function regularizedIncompleteBeta(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(
    logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x)
  );
  if (x < (a + 1) / (a + b + 2)) {
    return (bt * betacf(a, b, x)) / a;
  }
  return 1 - (bt * betacf(b, a, 1 - x)) / b;
}

function studentTTwoTailedP(tStat, df) {
  if (!Number.isFinite(tStat)) return 1.0;
  if (df > 1e5) {
    const p = 1 - errorFunction(Math.abs(tStat) / Math.sqrt(2));
    return Number.isFinite(p) ? Math.min(1, Math.max(0, p)) : 1.0;
  }
  const x = df / (df + tStat * tStat);
  const p = regularizedIncompleteBeta(0.5 * df, 0.5, x);
  return Number.isFinite(p) ? Math.min(1, Math.max(0, p)) : 1.0;
}

// -----------------------------------------------------------------------------
// DESeq2 式 Median-of-Ratios 正規化（ゼロ多め行列は poscounts フォールバック）
// -----------------------------------------------------------------------------
function estimateSizeFactorsMedianOfRatios(geneIndices, sampleIds, vectorsMap) {
  const m = sampleIds.length;
  const vectors = sampleIds.map((id) => vectorsMap.get(id));

  // Pass 1: 全サンプルで正の値を持つ遺伝子（DESeq2 標準）
  const logGeoMeans = [];
  const validGenes = [];
  for (const g of geneIndices) {
    let allPos = true;
    let logSum = 0;
    for (let j = 0; j < m; j += 1) {
      const c = vectors[j]?.[g] || 0;
      if (c <= 0) {
        allPos = false;
        break;
      }
      logSum += Math.log(c);
    }
    if (allPos) {
      validGenes.push(g);
      logGeoMeans.push(logSum / m);
    }
  }

  const sf = new Float64Array(m);
  if (validGenes.length >= 20) {
    for (let j = 0; j < m; j += 1) {
      const vec = vectors[j];
      const ratios = new Float64Array(validGenes.length);
      for (let k = 0; k < validGenes.length; k += 1) {
        ratios[k] = Math.log(vec[validGenes[k]]) - logGeoMeans[k];
      }
      ratios.sort();
      sf[j] = Math.exp(medianSorted(ratios));
    }
  } else {
    // Pass 2: poscounts 風フォールバック
    const posGeo = [];
    const posGenes = [];
    for (const g of geneIndices) {
      let posCount = 0;
      let logSum = 0;
      for (let j = 0; j < m; j += 1) {
        const c = vectors[j]?.[g] || 0;
        if (c > 0) {
          posCount += 1;
          logSum += Math.log(c);
        }
      }
      if (posCount > 0) {
        posGenes.push(g);
        posGeo.push(logSum / posCount);
      }
    }
    for (let j = 0; j < m; j += 1) {
      const vec = vectors[j];
      const vals = [];
      for (let k = 0; k < posGenes.length; k += 1) {
        const c = vec?.[posGenes[k]] || 0;
        if (c > 0) vals.push(Math.log(c) - posGeo[k]);
      }
      sf[j] = vals.length > 0 ? Math.exp(medianOf(vals)) : 1.0;
    }
  }

  // 安全チェック・ライブラリサイズ比フォールバック
  const libSizes = calculateLibrarySizes(sampleIds, vectorsMap);
  const avgLib = Object.values(libSizes).reduce((a, b) => a + b, 0) / m || 1;
  for (let j = 0; j < m; j += 1) {
    if (!Number.isFinite(sf[j]) || sf[j] <= 0) {
      sf[j] = (libSizes[sampleIds[j]] || avgLib) / avgLib;
    }
  }

  // 幾何平均が 1 になるようスケール（baseMean スケールを DESeq2 に揃える）
  let logSfSum = 0;
  for (let j = 0; j < m; j += 1) logSfSum += Math.log(sf[j]);
  const geoMeanSf = Math.exp(logSfSum / m) || 1;
  for (let j = 0; j < m; j += 1) sf[j] /= geoMeanSf;

  return sf;
}

// -----------------------------------------------------------------------------
// 新アルゴリズム：Median-of-Ratios + 経験ベイズモデレート t 検定（limma-trend 風）
// -----------------------------------------------------------------------------
function runModeratedTTest({
  geneNames,
  vectorsMap,
  numeratorSamples,
  denominatorSamples,
  parameters,
  inputGeneCount
}) {
  const denomIds = denominatorSamples.map(sampleId);
  const numIds = numeratorSamples.map(sampleId);
  const allIds = [...denomIds, ...numIds];
  const n1 = denomIds.length;
  const n2 = numIds.length;
  const m = n1 + n2;
  const d = n1 + n2 - 2;

  if (d <= 0) {
    throw new Error("Moderated t-test requires at least 3 samples in total (e.g., 2 vs 2).");
  }

  const results = new Array(geneNames.length);
  const testedIndices = [];

  for (let geneIndex = 0; geneIndex < geneNames.length; geneIndex += 1) {
    let geneTotalCount = 0;
    for (let j = 0; j < m; j += 1) {
      geneTotalCount += vectorsMap.get(allIds[j])?.[geneIndex] || 0;
    }

    if (parameters.preFiltering !== false && geneTotalCount < parameters.minimumCount) {
      results[geneIndex] = {
        gene_id: geneNames[geneIndex],
        baseMean: geneTotalCount / m,
        log2FoldChange: NaN,
        lfcSE: NaN,
        stat: NaN,
        pvalue: NaN,
        padj: NaN,
        direction: "Filtered / NA",
        significant: "no",
        prefilter_pass: false
      };
    } else {
      testedIndices.push(geneIndex);
    }
  }

  const gCount = testedIndices.length;
  if (gCount === 0) {
    return {
      resultRows: results,
      summary: {
        input_genes: inputGeneCount,
        genes_after_prefiltering: 0,
        tested_genes: 0,
        prior_df: "NA"
      }
    };
  }

  const sizeFactors = estimateSizeFactorsMedianOfRatios(testedIndices, allIds, vectorsMap);
  const vectors = allIds.map((id) => vectorsMap.get(id));

  // 正規化後の総カウント平均（CPMスケーリング基準）
  let normLibSum = 0;
  for (let j = 0; j < m; j += 1) {
    let s = 0;
    const vec = vectors[j];
    const sfj = sizeFactors[j];
    for (let k = 0; k < gCount; k += 1) {
      s += (vec?.[testedIndices[k]] || 0) / sfj;
    }
    normLibSum += s;
  }
  const meanNormLib = normLibSum / m || 1;
  const priorCount = 0.5;

  const baseMeans = new Float64Array(gCount);
  const avgLogExpr = new Float64Array(gCount);
  const lfcArr = new Float64Array(gCount);
  const s2Arr = new Float64Array(gCount);

  for (let k = 0; k < gCount; k += 1) {
    const g = testedIndices[k];
    let sumNorm = 0;
    let sum1 = 0;
    let sum2 = 0;
    const x1 = new Float64Array(n1);
    const x2 = new Float64Array(n2);

    for (let j = 0; j < n1; j += 1) {
      const norm = (vectors[j]?.[g] || 0) / sizeFactors[j];
      sumNorm += norm;
      const lx = Math.log2(((norm + priorCount) / meanNormLib) * 1e6);
      x1[j] = lx;
      sum1 += lx;
    }
    for (let j = 0; j < n2; j += 1) {
      const idx = n1 + j;
      const norm = (vectors[idx]?.[g] || 0) / sizeFactors[idx];
      sumNorm += norm;
      const lx = Math.log2(((norm + priorCount) / meanNormLib) * 1e6);
      x2[j] = lx;
      sum2 += lx;
    }

    const mean1 = sum1 / n1;
    const mean2 = sum2 / n2;
    let ss = 0;
    for (let j = 0; j < n1; j += 1) ss += (x1[j] - mean1) ** 2;
    for (let j = 0; j < n2; j += 1) ss += (x2[j] - mean2) ** 2;

    baseMeans[k] = sumNorm / m;
    avgLogExpr[k] = (sum1 + sum2) / m;
    lfcArr[k] = mean2 - mean1;
    s2Arr[k] = ss / d;
  }

  // 平均-分散トレンド推定（limma-trend 風ビン中央値 + 線形補間）
  const posIndices = [];
  for (let k = 0; k < gCount; k += 1) {
    if (s2Arr[k] > 1e-10) posIndices.push(k);
  }

  const s0RawArr = new Float64Array(gCount);
  let d0 = Infinity;
  let dfTotal = 1e6;

  if (posIndices.length >= 10) {
    posIndices.sort((a, b) => avgLogExpr[a] - avgLogExpr[b]);
    const nBins = Math.min(20, Math.max(1, Math.floor(posIndices.length / 15)));
    const binX = new Float64Array(nBins);
    const binY = new Float64Array(nBins);

    for (let b = 0; b < nBins; b += 1) {
      const start = Math.floor((b * posIndices.length) / nBins);
      const end = Math.floor(((b + 1) * posIndices.length) / nBins);
      const xs = [];
      const ys = [];
      for (let idx = start; idx < end; idx += 1) {
        const k = posIndices[idx];
        xs.push(avgLogExpr[k]);
        ys.push(Math.log(s2Arr[k]));
      }
      binX[b] = medianOf(xs);
      binY[b] = medianOf(ys);
    }

    const interpTrendLogVar = (aVal) => {
      if (nBins === 1 || aVal <= binX[0]) return binY[0];
      if (aVal >= binX[nBins - 1]) return binY[nBins - 1];
      for (let b = 0; b < nBins - 1; b += 1) {
        if (aVal <= binX[b + 1]) {
          const span = binX[b + 1] - binX[b];
          const w = span > 0 ? (aVal - binX[b]) / span : 0;
          return binY[b] + w * (binY[b + 1] - binY[b]);
        }
      }
      return binY[nBins - 1];
    };

    const trendLogVar = new Float64Array(gCount);
    for (let k = 0; k < gCount; k += 1) {
      trendLogVar[k] = interpTrendLogVar(avgLogExpr[k]);
    }

    // Smyth (2004) 経験ベイズ事前自由度 d0 と事前分散 s0^2 の推定
    const eShift = digamma(0.5 * d) - Math.log(0.5 * d);
    const zVals = new Float64Array(posIndices.length);
    let zSum = 0;
    for (let idx = 0; idx < posIndices.length; idx += 1) {
      const k = posIndices[idx];
      const z = Math.log(s2Arr[k]) - trendLogVar[k] - eShift;
      zVals[idx] = z;
      zSum += z;
    }
    const zMean = zSum / posIndices.length;
    let zVarSum = 0;
    for (let idx = 0; idx < posIndices.length; idx += 1) {
      zVarSum += (zVals[idx] - zMean) ** 2;
    }
    const zVar = zVarSum / (posIndices.length - 1);
    const targetTrigamma = zVar - trigamma(0.5 * d);
    const halfD0 = solveHalfD0FromTrigamma(targetTrigamma);
    d0 = Number.isFinite(halfD0) ? 2 * halfD0 : Infinity;

    const priorScaleAdjust = Number.isFinite(d0)
      ? Math.exp(zMean + digamma(halfD0) - Math.log(halfD0))
      : Math.exp(zMean);

    for (let k = 0; k < gCount; k += 1) {
      s0RawArr[k] = Math.exp(trendLogVar[k]) * priorScaleAdjust;
    }
    dfTotal = Number.isFinite(d0) ? d0 + d : 1e6;
  } else {
    // テスト対象遺伝子が極端に少ない場合の安全フォールバック
    const fallbackVar = posIndices.length > 0
      ? medianOf(posIndices.map((k) => s2Arr[k]))
      : 0.05;
    s0RawArr.fill(Math.max(fallbackVar, 1e-4));
    d0 = 10;
    dfTotal = d0 + d;
  }

  const seFactor = 1 / n1 + 1 / n2;
  for (let k = 0; k < gCount; k += 1) {
    const g = testedIndices[k];
    const s2Post = Number.isFinite(d0)
      ? (d0 * s0RawArr[k] + d * s2Arr[k]) / (d0 + d)
      : s0RawArr[k];
    const lfcSE = Math.sqrt(Math.max(s2Post * seFactor, 1e-12));
    const tStat = lfcArr[k] / lfcSE;
    const rawP = studentTTwoTailedP(tStat, dfTotal);

    results[g] = {
      gene_id: geneNames[g],
      baseMean: baseMeans[k],
      log2FoldChange: lfcArr[k],
      lfcSE,
      stat: tStat,
      pvalue: rawP,
      padj: rawP,
      direction: "NS",
      significant: "no",
      prefilter_pass: true
    };
  }

  const totalTests = adjustPValuesBenjaminiHochberg(results);
  for (const row of results) {
    const direction = classifyDirection(
      row,
      parameters.fdrThreshold,
      parameters.log2FoldChangeThreshold
    );
    row.direction = direction;
    row.significant = direction === "Up" || direction === "Down" ? "yes" : "no";
  }

  return {
    resultRows: results,
    summary: {
      input_genes: inputGeneCount,
      genes_after_prefiltering: gCount,
      tested_genes: totalTests,
      prior_df: Number.isFinite(d0) ? Number(d0.toFixed(2)) : "Inf"
    }
  };
}

// -----------------------------------------------------------------------------
// 公開エントリーポイント（fastMethod により新旧を切り替え）
// -----------------------------------------------------------------------------
export function runPairwiseZTest({
  geneNames,
  vectorsMap,
  numeratorSamples,
  denominatorSamples,
  parameters,
  inputGeneCount = geneNames.length
}) {
  const allSamples = [...denominatorSamples, ...numeratorSamples];
  const sampleIds = allSamples.map(sampleId);

  if (geneNames.length === 0 || sampleIds.length === 0) {
    throw new Error("No data matrix records allocated inside browser context.");
  }

  // デフォルトは新しい Empirical Bayes モデレート t 検定（"ztest" 指定時のみ従来版）
  if (parameters?.fastMethod !== "ztest") {
    return runModeratedTTest({
      geneNames,
      vectorsMap,
      numeratorSamples,
      denominatorSamples,
      parameters,
      inputGeneCount
    });
  }

  const numSamples = sampleIds.length;
  const librarySizes = calculateLibrarySizes(sampleIds, vectorsMap);
  const totalLibSum = Object.values(librarySizes).reduce((a, b) => a + b, 0);
  const avgLibSize = totalLibSum / numSamples || 1;
  const priorCount = 2.0;
  const results = [];
  let genesAfterPrefiltering = 0;

  for (let geneIndex = 0; geneIndex < geneNames.length; geneIndex += 1) {
    const gene = geneNames[geneIndex];
    let geneTotalCount = 0;

    for (const id of sampleIds) {
      geneTotalCount += vectorsMap.get(id)?.[geneIndex] || 0;
    }

    if (parameters.preFiltering !== false && geneTotalCount < parameters.minimumCount) {
      results.push({
        gene_id: gene,
        baseMean: geneTotalCount / numSamples,
        log2FoldChange: NaN,
        lfcSE: NaN,
        stat: NaN,
        pvalue: NaN,
        padj: NaN,
        direction: "Filtered / NA",
        significant: "no",
        prefilter_pass: false
      });
      continue;
    }

    genesAfterPrefiltering += 1;

    const log2CpmMap = {};
    for (const id of sampleIds) {
      const count = vectorsMap.get(id)?.[geneIndex] || 0;
      const librarySize = librarySizes[id] || 1;
      const adjustedPrior = priorCount * (librarySize / avgLibSize);
      log2CpmMap[id] = Math.log2(
        ((count + adjustedPrior) / (librarySize + 2 * adjustedPrior)) * 1000000
      );
    }

    const calcStats = (samples) => {
      const values = samples.map((sample) => log2CpmMap[sampleId(sample)] || 0);
      const n = values.length;
      const mean = values.reduce((a, b) => a + b, 0) / n;
      let variance = values.reduce((a, b) => a + (b - mean) ** 2, 0) / (n - 1);
      if (Number.isNaN(variance) || variance < 0.01) {
        variance = 0.01;
      }
      return { mean, var: variance, n };
    };

    const denominator = calcStats(denominatorSamples);
    const numerator = calcStats(numeratorSamples);
    const log2FoldChange = numerator.mean - denominator.mean;
    const bottomValue = (denominator.var / denominator.n) + (numerator.var / numerator.n);
    const safeBottom = Number.isNaN(bottomValue) || bottomValue < 1e-5 ? 1e-5 : bottomValue;
    const zStat = log2FoldChange / Math.sqrt(safeBottom);
    let rawP = 1 - errorFunction(Math.abs(zStat) / Math.sqrt(2));
    if (Number.isNaN(rawP)) {
      rawP = 1.0;
    }

    results.push({
      gene_id: gene,
      baseMean: geneTotalCount / numSamples,
      log2FoldChange,
      lfcSE: Math.sqrt(safeBottom),
      stat: zStat,
      pvalue: rawP,
      padj: rawP,
      direction: "NS",
      significant: "no",
      prefilter_pass: true
    });
  }

  const totalTests = adjustPValuesBenjaminiHochberg(results);

  for (const row of results) {
    const direction = classifyDirection(
      row,
      parameters.fdrThreshold,
      parameters.log2FoldChangeThreshold
    );
    row.direction = direction;
    row.significant = direction === "Up" || direction === "Down" ? "yes" : "no";
  }

  return {
    resultRows: results,
    summary: {
      input_genes: inputGeneCount,
      genes_after_prefiltering: genesAfterPrefiltering,
      tested_genes: totalTests
    }
  };
}
