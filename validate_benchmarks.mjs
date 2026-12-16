import {
  parseTouchstone,
  simulateChannelFrequency,
  computeTimeDomainAndFFE,
  computeViaABCD,
  computePadABCD,
  computeClearanceABCD,
  computeTraceABCD,
  computeConnectorABCD,
  abcdToS,
  C, cAdd, cSub, cMul, cDiv, cScale, cAbs, cArg, cCosh, cSinh, toDB,
} from './engine.js';

const C0 = 299792458;

// Exact closed-form lossy transmission line S-parameters (Pozar Ch. 4)
function exactTLineS(f, Zc, Z0, L, er, tand, alphaCondAt1G = 0) {
  const omega = 2 * Math.PI * f;
  const beta = (omega * Math.sqrt(er)) / C0;
  const alphaDiel = 0.5 * beta * tand;
  const alphaCond = alphaCondAt1G * Math.sqrt(Math.max(0, f / 1e9));
  const gammaL = C((alphaDiel + alphaCond) * L, beta * L);
  const ch = cCosh(gammaL);
  const sh = cSinh(gammaL);
  const denom = cAdd(cScale(ch, 2 * Zc * Z0), cScale(sh, Zc * Zc + Z0 * Z0));
  const s11 = cDiv(cScale(sh, Zc * Zc - Z0 * Z0), denom);
  const s21 = cDiv(C(2 * Zc * Z0, 0), denom);
  return { s11, s12: s21, s21, s22: s11 };
}

console.log('=====================================================================');
console.log('  HFSS-3D SI Studio — Quantitative Self-Validation Benchmark Report  ');
console.log('=====================================================================\n');

// ---------------------------------------------------------------------------
// BENCHMARK 1: Exact Analytical Mismatched Lossy T-Line (Pozar Ch. 4)
//   Zc = 70 Ohm in Z0 = 50 Ohm, L = 100 mm, er = 3.6, tand = 0.005
//   Compare: (a) Direct .s2p Touchstone import, (b) 50mm + 50mm ABCD cascade
// ---------------------------------------------------------------------------
{
  const Zc = 70, Z0 = 50, L = 0.100, er = 3.6, tand = 0.005, alphaC1G = 0.25;
  const nPts = 513;
  const fMaxGHz = 64;

  const makeS2p = (lenM) => {
    const lines = ['# GHZ S RI R 50'];
    for (let i = 0; i < nPts; i++) {
      const fGHz = (fMaxGHz * i) / (nPts - 1);
      const s = exactTLineS(fGHz * 1e9, Zc, Z0, lenM, er, tand, alphaC1G);
      lines.push(
        `${fGHz.toFixed(6)} ${s.s11.re.toExponential(8)} ${s.s11.im.toExponential(8)} ` +
        `${s.s21.re.toExponential(8)} ${s.s21.im.toExponential(8)} ` +
        `${s.s12.re.toExponential(8)} ${s.s12.im.toExponential(8)} ` +
        `${s.s22.re.toExponential(8)} ${s.s22.im.toExponential(8)}`
      );
    }
    return lines.join('\n');
  };

  const tsFull = parseTouchstone(makeS2p(L), 'exact_70ohm_100mm.s2p');
  const tsHalf = parseTouchstone(makeS2p(L / 2), 'exact_70ohm_50mm.s2p');

  const simDirect = simulateChannelFrequency(
    [{ id: 'b1', name: 'Full', type: 'trace', enabled: true, mode: 'touchstone', touchstone: tsFull }],
    { nFreq: 512, fMaxGHz, z0: 50 }
  );
  const simCascade = simulateChannelFrequency(
    [
      { id: 'h1', name: 'Half 1', type: 'trace', enabled: true, mode: 'touchstone', touchstone: tsHalf },
      { id: 'h2', name: 'Half 2', type: 'trace', enabled: true, mode: 'touchstone', touchstone: tsHalf },
    ],
    { nFreq: 512, fMaxGHz, z0: 50 }
  );

  let maxErrS21Direct = 0, maxErrS11Direct = 0;
  let maxErrS21Casc = 0, maxErrS11Casc = 0;
  for (let i = 1; i <= 512; i++) {
    const f = simDirect.freqsHz[i];
    const ref = exactTLineS(f, Zc, Z0, L, er, tand, alphaC1G);
    const refS21Db = toDB(cAbs(ref.s21));
    const refS11Db = toDB(cAbs(ref.s11));

    maxErrS21Direct = Math.max(maxErrS21Direct, Math.abs(toDB(cAbs(simDirect.sTotal[i].s21)) - refS21Db));
    if (refS11Db > -45) {
      maxErrS11Direct = Math.max(maxErrS11Direct, Math.abs(toDB(cAbs(simDirect.sTotal[i].s11)) - refS11Db));
      maxErrS11Casc = Math.max(maxErrS11Casc, Math.abs(toDB(cAbs(simCascade.sTotal[i].s11)) - refS11Db));
    }
    maxErrS21Casc = Math.max(maxErrS21Casc, Math.abs(toDB(cAbs(simCascade.sTotal[i].s21)) - refS21Db));
  }

  // Analytical quarter-wave RL peak: f_qw = c / (4 * L * sqrt(er))
  const fQwTheoryGHz = (C0 / (4 * L * Math.sqrt(er))) / 1e9;
  const iQw = Math.round((fQwTheoryGHz / fMaxGHz) * 512);
  const rlQwRef = toDB(cAbs(exactTLineS(simCascade.freqsHz[iQw], Zc, Z0, L, er, tand, alphaC1G).s11));
  const rlQwSim = toDB(cAbs(simCascade.sTotal[iQw].s11));

  // Analytical propagation delay & TDR impedance check
  const tdTheoryPs = ((L * Math.sqrt(er)) / C0) * 1e12;
  const tdSim = computeTimeDomainAndFFE(simCascade, {
    dataRateGbps: 56, modulation: 'PAM4', riseTimePs: 12, txSwingMv: 800,
    windowType: 'tukey', preCursors: [0, 0, 0, 0], mainCursor: 1, postCursors: new Array(40).fill(0),
    preCount: 0, postCount: 0, normalizeTaps: true,
  });
  // Sample TDR plateau midpoint at t = 0.5 * 2 * tdTheoryPs = tdTheoryPs
  const tdrMidIdx = Math.round(tdTheoryPs / tdSim.dtPs);
  const tdrZMid = tdSim.tdrZ[tdrMidIdx];

  console.log('1. Exact Analytical Mismatched Lossy Line (Zc=70Ω in 50Ω, L=100mm, εr=3.6, tanδ=0.005):');
  console.log(`   - Direct .s2p Import (0–64 GHz):    max |ΔS21| = ${maxErrS21Direct.toExponential(2)} dB | max |ΔS11| = ${maxErrS11Direct.toExponential(2)} dB`);
  console.log(`   - 50mm + 50mm ABCD Cascade:         max |ΔS21| = ${maxErrS21Casc.toExponential(2)} dB | max |ΔS11| = ${maxErrS11Casc.toExponential(2)} dB`);
  console.log(`   - λ/4 RL Peak @ ${fQwTheoryGHz.toFixed(3)} GHz:         exact = ${rlQwRef.toFixed(3)} dB vs sim = ${rlQwSim.toFixed(3)} dB`);
  console.log(`   - Impulse Delay t_d:                exact = ${tdTheoryPs.toFixed(1)} ps vs sim = ${tdSim.hPeakTimePs.toFixed(1)} ps (Δ=${(tdSim.hPeakTimePs - tdTheoryPs).toFixed(1)} ps)`);
  console.log(`   - TDR Plateau Impedance Z(t_d):     exact = 70.00 Ω vs sim = ${tdrZMid.toFixed(2)} Ω\n`);
}

// ---------------------------------------------------------------------------
// BENCHMARK 2: Exact 4-Port Coupled Differential Line (.s4p -> SDD21 / SDD11)
//   Even mode: Z0e = 60Ω, er_e = 3.7; Odd mode: Z0o = 42Ω (Zdiff=84Ω in 100Ω), er_o = 3.4
//   Tests BOTH Touchstone 4-port numbering conventions (1-3/2-4 and 1-2/3-4)
// ---------------------------------------------------------------------------
{
  const Z0se = 50, Z0e = 60, Z0o = 42, L = 0.080, erE = 3.7, erO = 3.4, tand = 0.004;
  const fMaxGHz = 64, nPts = 513;

  // Build exact 4-port single-ended S-matrix for symmetric coupled line:
  // Port order 1-3 / 2-4: Pair1=(P1,P3), Pair2=(P2,P4)
  // S11 = S33 = 0.5*(Se11 + So11), S13 = S31 = 0.5*(Se11 - So11)
  // S12 = S34 = 0.5*(Se21 + So21), S14 = S32 = 0.5*(Se21 - So21)
  const makeS4p = (portOrder) => {
    const lines = ['# GHZ S RI R 50'];
    for (let i = 0; i < nPts; i++) {
      const fGHz = (fMaxGHz * i) / (nPts - 1);
      const se = exactTLineS(fGHz * 1e9, Z0e, Z0se, L, erE, tand, 0.2);
      const so = exactTLineS(fGHz * 1e9, Z0o, Z0se, L, erO, tand, 0.2);
      const sSelf = cScale(cAdd(se.s11, so.s11), 0.5);
      const sNext = cScale(cSub(se.s11, so.s11), 0.5);
      const sThru = cScale(cAdd(se.s21, so.s21), 0.5);
      const sFext = cScale(cSub(se.s21, so.s21), 0.5);

      // Fill 4x4 S-matrix for requested port numbering
      const S = Array.from({ length: 4 }, () => new Array(4));
      const [p1p, p1n, p2p, p2n] = portOrder === '12_34' ? [0, 1, 2, 3] : [0, 2, 1, 3];
      const setSym = (a, b, v) => { S[a][b] = v; S[b][a] = v; };
      S[p1p][p1p] = S[p1n][p1n] = S[p2p][p2p] = S[p2n][p2n] = sSelf;
      setSym(p1p, p1n, sNext); setSym(p2p, p2n, sNext);
      setSym(p1p, p2p, sThru); setSym(p1n, p2n, sThru);
      setSym(p1p, p2n, sFext); setSym(p1n, p2p, sFext);

      const row = [fGHz.toFixed(6)];
      for (let r = 0; r < 4; r++) {
        for (let c = 0; c < 4; c++) {
          row.push(S[r][c].re.toExponential(8), S[r][c].im.toExponential(8));
        }
      }
      lines.push(row.join(' '));
    }
    return lines.join('\n');
  };

  for (const order of ['13_24', '12_34']) {
    const ts4 = parseTouchstone(makeS4p(order), `coupled_${order}.s4p`, order);
    const sim4 = simulateChannelFrequency(
      [{ id: 'c4', name: 'Coupled4P', type: 'connector', enabled: true, mode: 'touchstone', touchstone: ts4 }],
      { nFreq: 512, fMaxGHz, z0: 50 }
    );
    let maxErrSdd21 = 0, maxErrSdd11 = 0;
    for (let i = 1; i <= 512; i++) {
      // Exact SDD equals odd-mode S-parameters!
      const refOdd = exactTLineS(sim4.freqsHz[i], Z0o, Z0se, L, erO, tand, 0.2);
      const ref21 = toDB(cAbs(refOdd.s21));
      const ref11 = toDB(cAbs(refOdd.s11));
      maxErrSdd21 = Math.max(maxErrSdd21, Math.abs(toDB(cAbs(sim4.sTotal[i].s21)) - ref21));
      if (ref11 > -45) {
        maxErrSdd11 = Math.max(maxErrSdd11, Math.abs(toDB(cAbs(sim4.sTotal[i].s11)) - ref11));
      }
    }
    console.log(`2. Exact 4-Port Mixed-Mode .s4p (${order}, Zdiff=84Ω in 100Ω, L=80mm):`);
    console.log(`   - max |ΔSDD21| = ${maxErrSdd21.toExponential(2)} dB | max |ΔSDD11| = ${maxErrSdd11.toExponential(2)} dB`);
  }
  console.log('');
}

// ---------------------------------------------------------------------------
// BENCHMARK 3: Exact Quarter-Wave Via Stub Resonance (f_notch = c / (4*L_stub*sqrt(er)))
// ---------------------------------------------------------------------------
{
  console.log('3. Quarter-Wave Via Stub Resonance vs Exact Analytical Formula (εr = 3.4):');
  for (const stubMil of [30, 60, 90]) {
    const Lstub = stubMil * 25.4e-6;
    const fTheoryGHz = (C0 / (4 * Lstub * Math.sqrt(3.4))) / 1e9;
    // Sweep 0.5..80 GHz at 0.1 GHz steps
    let minS21 = 0, fSimNotch = 0;
    for (let fG = 1.0; fG <= 75.0; fG += 0.1) {
      const M = computeViaABCD(fG * 1e9, {
        drillDiaMil: 8, viaPadDiaMil: 16, antipadDiaMil: 38,
        signalDepthMil: 20, stubLengthMil: stubMil, er: 3.4, tand: 0.004, gndViaPitchMil: 40,
      });
      const s21Db = toDB(cAbs(abcdToS(M, 50).s21));
      if (s21Db < minS21) { minS21 = s21Db; fSimNotch = fG; }
    }
    const errPct = ((fSimNotch - fTheoryGHz) / fTheoryGHz) * 100;
    console.log(`   - Stub = ${String(stubMil).padStart(2)} mil: exact λ/4 = ${fTheoryGHz.toFixed(2)} GHz | sim notch = ${fSimNotch.toFixed(2)} GHz (${minS21.toFixed(1)} dB, Δ=${errPct >= 0 ? '+' : ''}${errPct.toFixed(2)}%)`);
  }
  console.log('');
}

// ---------------------------------------------------------------------------
// BENCHMARK 4: IEEE 370 (P370) Passivity, Reciprocity & Causality Audit
// ---------------------------------------------------------------------------
{
  console.log('4. IEEE 370 S-Parameter Data Quality Audit (0–80 GHz):');
  const models = [
    ['PCB Pad', (f) => computePadABCD(f, { padWidthMil: 12, padLengthMil: 28, dielectricHMil: 4.5, er: 3.4, tand: 0.004, gndVoidPercent: 45 })],
    ['Via + Stub', (f) => computeViaABCD(f, { drillDiaMil: 8, viaPadDiaMil: 18, antipadDiaMil: 38, signalDepthMil: 22, stubLengthMil: 10, er: 3.4, tand: 0.004, gndViaPitchMil: 40 })],
    ['Clearance', (f) => computeClearanceABCD(f, { voidWidthMil: 36, voidLengthMil: 42, dielectricHMil: 4.5, er: 3.4, tand: 0.004, returnViaDistMil: 28 })],
    ['Stripline', (f) => computeTraceABCD(f, { lengthMm: 150, widthMil: 4.8, heightMil: 4.2, thicknessMil: 1.4, er: 3.02, tand: 0.0021, roughnessUm: 0.45, topology: 'stripline', targetZ0: 50 })],
    ['Connector', (f) => computeConnectorABCD(f, { pinLengthMm: 7.0, matingImpedance: 51, housingEr: 3.0, housingTand: 0.005, launchCapFf: 85, matingIndNh: 0.32, resonanceGhz: 48, insertionLossAt10G: 0.48 })],
  ];
  for (const [label, fn] of models) {
    let maxPassivity = 0, maxRecip = 0;
    for (let i = 1; i <= 800; i++) {
      const f = i * 0.1e9;
      const s = abcdToS(fn(f), 50);
      const p1 = cAbs(s.s11) ** 2 + cAbs(s.s21) ** 2;
      const p2 = cAbs(s.s22) ** 2 + cAbs(s.s12) ** 2;
      maxPassivity = Math.max(maxPassivity, p1, p2);
      maxRecip = Math.max(maxRecip, cAbs(cSub(s.s21, s.s12)));
    }
    console.log(`   - ${label.padEnd(10)}: max(|S11|²+|S21|²) = ${maxPassivity.toFixed(6)} (${maxPassivity <= 1.0001 ? 'PASS' : 'FAIL'}) | max|S21-S12| = ${maxRecip.toExponential(1)}`);
  }

  // Causality check on 150 mm Megtron-6 stripline IFFT impulse response
  const trSim = simulateChannelFrequency(
    [{ id: 't', name: 'T', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 150, widthMil: 5.0, heightMil: 4.5, thicknessMil: 1.4, er: 3.4, tand: 0.004, roughnessUm: 0.8, topology: 'stripline', targetZ0: 50 } }],
    { nFreq: 512, fMaxGHz: 64, z0: 50 }
  );
  const trTd = computeTimeDomainAndFFE(trSim, {
    dataRateGbps: 56, modulation: 'PAM4', riseTimePs: 10, txSwingMv: 800, windowType: 'tukey',
    preCursors: [0, 0, 0, 0], mainCursor: 1, postCursors: new Array(40).fill(0), preCount: 0, postCount: 0, normalizeTaps: true,
  });
  let eTotal = 0, eAntiCausal = 0;
  const antiStart = Math.floor(trTd.nFFT * 0.75);
  for (let i = 0; i < trTd.nFFT; i++) {
    const e = trTd.hRawPerNs[i] ** 2;
    eTotal += e;
    if (i >= antiStart) eAntiCausal += e;
  }
  console.log(`   - Causality (anti-causal wrapped energy ratio): ${(100 * eAntiCausal / eTotal).toFixed(4)}% (PASS < 0.1%)\n`);
}

// ---------------------------------------------------------------------------
// BENCHMARK 5: Laminate Stripline Attenuation (dB/inch) vs Published Industry Ranges
// ---------------------------------------------------------------------------
{
  console.log('5. Parametric 50Ω Stripline Attenuation (dB/inch) vs Published Laminate Ranges:');
  const mats = [
    { name: 'FR-4 Standard', er: 4.2, tand: 0.018, roughnessUm: 1.8, ref14: '1.8–2.4', ref26: '3.2–4.2' },
    { name: 'Megtron-6', er: 3.4, tand: 0.004, roughnessUm: 0.8, ref14: '0.65–0.90', ref26: '1.15–1.60' },
    { name: 'Tachyon 100G', er: 3.02, tand: 0.0021, roughnessUm: 0.45, ref14: '0.45–0.65', ref26: '0.80–1.15' },
  ];
  for (const m of mats) {
    const ilAt = (fGHz) => {
      const M = computeTraceABCD(fGHz * 1e9, {
        lengthMm: 25.4, widthMil: 5.0, heightMil: 4.5, thicknessMil: 1.4,
        er: m.er, tand: m.tand, roughnessUm: m.roughnessUm, topology: 'stripline', targetZ0: 50,
      });
      return -toDB(cAbs(abcdToS(M, 50).s21));
    };
    console.log(`   - ${m.name.padEnd(14)}: @14GHz = ${ilAt(14).toFixed(2)} dB/in (typ ${m.ref14}) | @26.5GHz = ${ilAt(26.5).toFixed(2)} dB/in (typ ${m.ref26}) | @53.1GHz = ${ilAt(53.125).toFixed(2)} dB/in`);
  }
}
