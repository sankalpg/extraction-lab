/* Coffee extraction model.
 * A reduced three-pool (surface, kernel, resistant) kinetic model after Moroney et al. (2015, 2016),
 * with rates fitted to Schmieder et al. (2023, espresso) and Liang et al. (2021, immersion),
 * with a Darcy-flow percolation bed and a clogging heuristic after Cameron et al. (2020).
 * Compound-specific speeds follow the ordering measured by Schmieder et al. (2023),
 * Ludwig et al. (2012) and Sanchez-Lopez et al. (2016). Values marked ASSUMPTION are
 * illustrative choices, not fitted to a data set.
 */
(function (root) {
  'use strict';

  // mg of extractable material per g of medium-roast coffee (ASSUMPTION: typical literature magnitudes)
  // speed: relative rate constant. fastQ: scales the share sitting in the fast (surface) pool.
  // Ea: activation energy for the rate (kJ/mol). hT: how strongly the extractable ceiling falls with cooler water.
  // pP: sensitivity to espresso pressure. All per-compound numbers below are ASSUMPTIONS guided by the cited ordering.
  var COMPOUNDS = [
    { id: 'caffeine', name: 'Caffeine', M: 11.8, speed: 0.6, fastQ: 0.8, Ea: 12, hT: 0.0, acc: 0.95, pP: 0, note: 'Bitter, stimulant. Extracts a little slower than total solids in espresso.' },
    { id: 'carbs', name: 'Sweet & body carbohydrates', M: 75, speed: 0.7, fastQ: 0.9, Ea: 15, hT: 0.0, acc: 0.62, pP: 0, note: 'Soluble polysaccharides and caramelised sugars. Roundness, body, perceived sweetness.' },
    { id: 'bright', name: 'Bright aromatics', M: 0.8, speed: 2.0, fastQ: 1.2, Ea: 9, hT: 0.0, acc: 0.95, pP: 0, note: 'Polar volatiles (fruity, buttery, caramel notes). Peak very early.' },
    { id: 'acids', name: 'Organic acids', M: 28, speed: 1.5, fastQ: 1.2, Ea: 7, hT: 0.0, acc: 0.97, pP: 0, note: 'Citric, malic, acetic, quinic. Very soluble, first out. Sourness and brightness.' },
    { id: 'cga', name: 'Chlorogenic acids', M: 22, speed: 0.85, fastQ: 1.0, Ea: 13, hT: 0.0, acc: 0.93, pP: 0, note: 'Caffeoylquinic acids. Acidity, some bitterness and astringency.' },
    { id: 'roasty', name: 'Roasty aromatics', M: 0.7, speed: 0.5, fastQ: 0.5, Ea: 19, hT: 0.06, acc: 0.75, pP: 0.04, note: 'Less polar volatiles (roasty, smoky, earthy). Arrive late, favoured by heat and pressure.' },
    { id: 'melanoidins', name: 'Melanoidins', M: 85, speed: 0.6, fastQ: 0.8, Ea: 18, hT: 0.0, acc: 0.6, pP: 0.04, note: 'Brown roast polymers. Body, colour, roast bitterness.' },
    { id: 'harsh', name: 'Harsh bitters & astringents', M: 12, speed: 0.4, fastQ: 0.5, Ea: 23, hT: 0.0, acc: 0.6, pP: 0.04, note: 'Di-caffeoylquinic acids, lactones, phenylindanes. Slowest; dominate over-extraction.' },
    // tracked for TDS, drawn as neutral "other"
    { id: 'minerals', name: 'Minerals & other solubles', M: 45, speed: 1.5, fastQ: 1.2, Ea: 6, hT: 0.0, acc: 0.95, pP: 0, other: true },
    { id: 'trig', name: 'Trigonelline', M: 5.6, speed: 1.1, fastQ: 1.1, Ea: 9, hT: 0.0, acc: 0.97, pP: 0, other: true },
    { id: 'lipids', name: 'Lipids', M: 3, speed: 0.5, fastQ: 0.6, Ea: 18, hT: 0.05, acc: 0.5, pP: 0.06, other: true }
  ];

  // ASSUMPTION: roast multipliers on extractable content, and on overall rate (darker = more porous, more soluble)
  var ROAST = {
    light: { rate: 0.85, M: { acids: 1.25, cga: 1.35, melanoidins: 0.75, harsh: 0.7, roasty: 0.7, bright: 1.2 } },
    medium: { rate: 1.0, M: {} },
    dark: { rate: 1.15, M: { acids: 0.7, cga: 0.55, melanoidins: 1.2, harsh: 1.5, roasty: 1.4, bright: 0.7 } }
  };

  var TUNE = { cSat: 400, resSlow: 120, tk: 20, ts: 1.2, cellLayer: 60, fines: 0.08, finesFine: 0.38, bedHold: 0.9, cells: 2 };
  var C_SAT = 300;      // g/L. Set so the first espresso drops reach the ~25-30% w/w measured by Schmieder et al. (2023)
  var T_REF = 93;       // deg C
  var R_GAS = 8.314e-3; // kJ/mol/K

  function viscosity(Tc) { // water, Pa.s
    return 2.414e-5 * Math.pow(10, 247.8 / (Tc + 273.15 - 140));
  }
  function clamp(x, a, b) { return Math.max(a, Math.min(b, x)); }

  // Two time scales an order of magnitude apart, as measured by Moroney (2016). The kernel constant is fitted
  // to Schmieder (2023) and Liang (2021); see the validation table on the page.
  function tauSurface(d) { return TUNE.ts * Math.pow(d / 400, 3); }
  function tauKernel(d) { return TUNE.tk * Math.pow(d / 400, 2); }
  // Share of solubles in broken surface cells + fines. ASSUMPTION: one ~30 um cell layer each side, plus 8% fines
  function fastShare(d) { return clamp(1 - Math.pow(1 - Math.min(1, TUNE.cellLayer / d), 3) + TUNE.fines + TUNE.finesFine * clamp((850 - d) / 550, 0, 1), 0.05, 0.9); }
  // Extractable ceiling grows slightly for finer grinds (Moroney: ~28% coarse, ~32% fine at exhaustion)
  function grindCeiling(d) { return clamp(1.07 - 0.00012 * d, 0.93, 1.06); }

  function buildKinetics(p) {
    var roast = ROAST[p.roast] || ROAST.medium;
    var T = p.temp, TK = T + 273.15, TrefK = T_REF + 273.15;
    var d = p.grind;
    var phi = fastShare(d), ts = tauSurface(d), tk = tauKernel(d), gc = grindCeiling(d);
    var agit = p.agitation === 'low' ? 0.8 : p.agitation === 'high' ? 1.25 : 1;
    var press = p.method === 'espresso' ? p.pressure : 1;
    return COMPOUNDS.map(function (c) {
      var arr = Math.exp(-(c.Ea / R_GAS) * (1 / TK - 1 / TrefK));
      var ceil = Math.min(1.1, Math.exp(-c.hT * (T_REF - T) / 10));
      var pf = p.method === 'espresso' ? Math.max(0.6, 1 + c.pP * (press - 9)) : 1;
      var M = c.M * (roast.M[c.id] || 1) * ceil * gc;      // mg/g
      var f = clamp(phi * c.fastQ, 0.03, 0.95);
      return {
        id: c.id, M: M, fast: f * c.acc, slow: (1 - f) * c.acc, res: 1 - c.acc,
        kRes: c.speed * arr * roast.rate * pf / tk / TUNE.resSlow,
        kFast: c.speed * arr * roast.rate * agit * pf / ts,
        kSlow: c.speed * arr * roast.rate * pf / tk
      };
    });
  }

  function simulate(p) {
    var kin = buildKinetics(p);
    var n = kin.length;
    var dose = p.dose;
    var out = { t: [], cup: [], cupMass: [], tds: [], ey: [], stream: [], streamTds: [], flow: [], phase: [], phases: [], water: [] };
    var k, i;

    var mu = viscosity(p.temp) / viscosity(T_REF);
    var method = p.method;
    var N = method === 'espresso' ? TUNE.cells : 1;
    var dt = method === 'espresso' ? 0.02 : 0.05;
    var tMax = p.tMax || (method === "espresso" ? 60 : method === "pourover" ? 900 : 600);
    var recEvery = method === 'espresso' ? 0.25 : 1;

    // solids per cell (g), fast and slow pools
    var sF = [], sS = [], sR = [], L = [];
    for (k = 0; k < N; k++) {
      sF.push(new Float64Array(n)); sS.push(new Float64Array(n)); sR.push(new Float64Array(n)); L.push(new Float64Array(n));
      for (i = 0; i < n; i++) {
        var tot = kin[i].M / 1000 * dose / N;
        sF[k][i] = tot * kin[i].fast; sS[k][i] = tot * kin[i].slow; sR[k][i] = tot * kin[i].res;
      }
    }
    var cup = new Float64Array(n), cupMass = 0;
    var wet = 0, gas = 1, waterIn = 0;
    var V = 0; // liquid held in bed/slurry, g

    // ---- method specific hydraulics ----
    var es = null, po = null;
    if (method === 'espresso') {
      var d = p.grind, P = p.pressure, pi = p.preinfusion;
      // ASSUMPTION (after Cameron et al.): below a pressure-dependent grind size, part of the bed clogs and water channels
      var chi = clamp(Math.sqrt(P / 9) * Math.pow(280 / d, 3) - 1, 0, 1) * (pi >= 3 ? 0.6 : 1);
      es = {
        Vbed: TUNE.bedHold * dose, chi: chi, access: 1 - 0.3 * chi,
        // Darcy: Q ~ k(d) P / (mu L); k ~ d^2 (Kozeny-Carman); bed depth ~ dose. Calibrated to ~1.3 g/s at 300 um, 9 bar, 18 g
        Q0: 1.3 * Math.pow(d / 300, 2) * (P / 9) * (18 / dose) / mu * (1 + 0.5 * chi),
        fixedFlow: p.fixedFlow || 0,
        fillRate: pi > 0 ? 4 : 6, pi: pi
      };
      out.channeling = chi;
    } else if (method === 'pourover') {
      var total = dose * p.ratio;
      var bloomW = Math.min(total, p.bloomWater * dose);
      var bloomT = bloomW > 0 ? p.bloomTime : 0;
      var pours = [];
      var rate = 6; // g/s kettle
      if (bloomW > 0) pours.push({ t0: 0, t1: bloomW / rate, rate: rate });
      var rest = total - bloomW, np = Math.max(1, p.pours);
      var start = bloomW > 0 ? Math.max(bloomT, bloomW / rate) : 0;
      var end = Math.max(start + rest / rate, p.pourEnd);
      var each = rest / np, slot = (end - start) / np;
      for (k = 0; k < np; k++) {
        var dur = Math.min(slot, each / rate);
        pours.push({ t0: start + k * slot, t1: start + k * slot + dur, rate: each / dur });
      }
      po = {
        total: total, pours: pours, retain: 2.0 * dose, bloomEnd: bloomW > 0 ? start : 0, pourEnd: pours[pours.length - 1].t1,
        // gravity drain; calibrated to ~3 g/s at 700 um with a full cone. Clogging by fines not modelled.
        Qd: 3.0 * Math.pow(p.grind / 700, 2) / mu
      };
    }
    if (es) for (k = 0; k < N; k++) for (i = 0; i < n; i++) { sF[k][i] *= es.access; sS[k][i] *= es.access; sR[k][i] *= es.access; } // clogged zones are bypassed
    var tauWet = method === 'espresso' ? 2 : (method === 'pourover' ? 8 : 10) / (p.agitation === 'high' ? 1.5 : p.agitation === 'low' ? 0.7 : 1);

    var t = 0, nextRec = 0, done = false, drainedAt = null, firstDrop = null;
    var dM = new Float64Array(n);
    var steps = Math.round(tMax / dt);
    for (var s = 0; s <= steps && !done; s++) {
      t = s * dt;
      var Qin = 0, Qout = 0, phase = '';
      // ---------- hydraulics ----------
      if (method === 'espresso') {
        if (V < es.Vbed - 1e-9) { Qin = es.fillRate; phase = es.pi > 0 ? 'Pre-infusion' : 'Filling'; }
        else if (t < es.pi) { phase = 'Pre-infusion'; }
        else {
          var extFrac = 0; // puck opens up as solids leave (ASSUMPTION)
          for (i = 0; i < n; i++) extFrac += cup[i];
          extFrac /= (0.22 * dose);
          Qout = es.fixedFlow || es.Q0 * (1 + 0.5 * clamp(extFrac, 0, 1));
          Qin = Qout; phase = 'Extraction';
        }
      } else if (method === 'pourover') {
        for (k = 0; k < po.pours.length; k++) if (t >= po.pours[k].t0 && t < po.pours[k].t1) Qin = po.pours[k].rate;
        var free = V - po.retain;
        var held = t < (p.holdUntil || 0);
        if (free > 0 && !held) Qout = Math.min(free / dt, po.Qd * (0.25 + 0.75 * Math.sqrt(clamp(free / 150, 0, 1))));
        if (t < po.bloomEnd) phase = 'Bloom';
        else if (t < po.pourEnd) phase = 'Pouring';
        else if (held) phase = 'Steeping';
        else if (Qout > 0.02) phase = 'Drawdown';
        else { phase = 'Drained'; if (drainedAt === null) drainedAt = t; }
      } else {
        if (s === 0) { V = dose * p.ratio; waterIn = V; }
        phase = 'Steeping';
      }
      waterIn += Qin * dt;
      if (Qout > 0 && firstDrop === null) firstDrop = t;

      // ---------- wetting and CO2 (ASSUMPTION) ----------
      var wetTarget = method === 'immersion' ? 1 : Math.min(1, waterIn / (method === 'espresso' ? es.Vbed : 2 * dose));
      wet += (wetTarget - wet) * dt / tauWet;
      var gasPenalty = 1;
      if (method === 'pourover') {
        if (waterIn > 0) gas -= gas * dt / 15;
        gasPenalty = 1 - 0.5 * gas * clamp(Qout / 2, 0, 1);
      }

      // ---------- record ----------
      if (t >= nextRec - 1e-9) {
        nextRec += recEvery;
        var tot = 0; for (i = 0; i < n; i++) tot += cup[i];
        var cm = method === 'immersion' ? Math.max(0, V - 2.0 * dose) : cupMass;
        var cupNow = new Float64Array(n);
        var lastL = L[N - 1], Vc = (V / N) || 1e-9, st = new Float64Array(n), stTot = 0;
        if (method === 'immersion') {
          // cup = liquid you can pour off (the grounds keep ~2 g/g)
          var fr = V > 0 ? cm / V : 0;
          for (i = 0; i < n; i++) cupNow[i] = L[0][i] * fr;
          tot = 0; for (i = 0; i < n; i++) tot += cupNow[i];
          for (i = 0; i < n; i++) { st[i] = dM[i] / dt; stTot += st[i]; }   // dissolving right now, g/s
        } else {
          for (i = 0; i < n; i++) { cupNow[i] = cup[i]; st[i] = lastL[i] / Vc * Qout; stTot += st[i]; } // g/s leaving
        }
        out.t.push(t); out.cup.push(cupNow); out.cupMass.push(cm);
        out.tds.push(cm > 0.05 ? 100 * tot / cm : 0);
        out.ey.push(100 * tot / dose);
        out.stream.push(st);
        out.streamTds.push(method === 'immersion' ? 0 : (Qout > 0 ? 100 * stTot / Qout : 0));
        out.flow.push(Qout); out.phase.push(phase); out.water.push(waterIn);
        if (!out.phases.length || out.phases[out.phases.length - 1].name !== phase) out.phases.push({ name: phase, t0: t });
      }
      if (method === 'pourover' && drainedAt !== null && t > drainedAt + 8) { done = true; break; }

      // ---------- dissolution ----------
      var Vcell = V / N;
      for (i = 0; i < n; i++) dM[i] = 0;
      if (Vcell > 1e-6) {
        for (k = 0; k < N; k++) {
          var Lk = L[k], ctot = 0;
          for (i = 0; i < n; i++) ctot += Lk[i];
          var drive = Math.max(0, 1 - (ctot / Vcell * 1000) / TUNE.cSat) * wet * gasPenalty;
          for (i = 0; i < n; i++) {
            var a = Math.min(sF[k][i], kin[i].kFast * sF[k][i] * drive * dt);
            var b = Math.min(sS[k][i], kin[i].kSlow * sS[k][i] * drive * dt);
            var c3 = Math.min(sR[k][i], kin[i].kRes * sR[k][i] * drive * dt);
            sF[k][i] -= a; sS[k][i] -= b; sR[k][i] -= c3; Lk[i] += a + b + c3; dM[i] += a + b + c3;
          }
        }
      }
      // ---------- transport ----------
      if (method === 'espresso') {
        if (Qout > 0) {
          var fmove = Math.min(1, Qout * dt / Vcell);
          for (k = N - 1; k >= 0; k--) {
            for (i = 0; i < n; i++) {
              var mv = L[k][i] * fmove;
              L[k][i] -= mv;
              if (k === N - 1) cup[i] += mv; else L[k + 1][i] += mv;
            }
          }
          cupMass += Qout * dt;
        } else V = Math.min(es.Vbed, V + Qin * dt);
      } else if (method === 'pourover') {
        if (Qout > 0 && V > 0) {
          var fo = Math.min(1, Qout * dt / V);
          for (i = 0; i < n; i++) { var m2 = L[0][i] * fo; L[0][i] -= m2; cup[i] += m2; }
          cupMass += Qout * dt;
        }
        V += (Qin - Qout) * dt;
      }
    }
    out.kin = kin; out.firstDrop = firstDrop; out.drainedAt = drainedAt;
    out.maxExtractable = kin.reduce(function (a, c) { return a + c.M; }, 0) / 10; // % of dose
    return out;
  }

  var api = { COMPOUNDS: COMPOUNDS, simulate: simulate, fastShare: fastShare, tauSurface: tauSurface, tauKernel: tauKernel, C_SAT: C_SAT, TUNE: TUNE };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.CoffeeModel = api;
})(typeof window !== 'undefined' ? window : this);
