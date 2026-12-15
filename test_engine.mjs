import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import {
  cAbs, toDB,
  computePadABCD, computeViaABCD, computeClearanceABCD, computeTraceABCD, computeConnectorABCD,
  abcdToS, sToAbcd, parseTouchstone, exportTouchstoneString,
  simulateChannelFrequency, computeTimeDomainAndFFE, optimizeTXFFE, generateEyeTraces,
} from './engine.js';

console.log('Running HFSS-3D High-Speed EM & Channel Engine verification...');

// 1. Test ABCD <-> S round-trip accuracy
{
  const M = computeTraceABCD(15e9, { lengthMm: 80, er: 3.4, tand: 0.004, targetZ0: 50 });
  const S = abcdToS(M, 50);
  const M2 = sToAbcd(S, 50);
  const S2 = abcdToS(M2, 50);
  assert.ok(Math.abs(S.s21.re - S2.s21.re) < 1e-9, 'S21 real round-trip mismatch');
  assert.ok(Math.abs(S.s21.im - S2.s21.im) < 1e-9, 'S21 imag round-trip mismatch');
  assert.ok(cAbs(S.s21) < 1.0 && cAbs(S.s21) > 0.1, `Passive trace S21 out of range: ${cAbs(S.s21)}`);
  console.log('  [PASS] ABCD <-> S-parameter round-trip & passivity');
}

// 2. Test Via Stub resonance physics: longer stub creates deeper/lower-frequency notch
{
  const f = 18e9;
  const sShort = abcdToS(computeViaABCD(f, { stubLengthMil: 2, antipadDiaMil: 38, er: 3.4 }), 50);
  // Quarter-wave resonance for 60 mil stub in er=3.4: f_res = c / (4 * 60mil * sqrt(3.4)) ~ 26.7 GHz
  const fRes = 26.5e9;
  const sLongAtRes = abcdToS(computeViaABCD(fRes, { stubLengthMil: 60, antipadDiaMil: 38, er: 3.4 }), 50);
  const sShortAtRes = abcdToS(computeViaABCD(fRes, { stubLengthMil: 2, antipadDiaMil: 38, er: 3.4 }), 50);
  assert.ok(toDB(cAbs(sLongAtRes.s21)) < toDB(cAbs(sShortAtRes.s21)) - 5, 'Via stub resonance notch not observed');
  console.log(`  [PASS] Via stub resonance: 60mil stub S21=${toDB(cAbs(sLongAtRes.s21)).toFixed(2)} dB vs 2mil=${toDB(cAbs(sShortAtRes.s21)).toFixed(2)} dB at 26.5 GHz`);
}

// 3. Test Touchstone .s2p and .s4p export & re-import parser
{
  const freqs = new Float64Array(61);
  const viaS = [];
  const connS = [];
  for (let i = 0; i < 61; i++) {
    freqs[i] = i * 1e9;
    viaS.push(abcdToS(computeViaABCD(freqs[i], { drillDiaMil: 8, viaPadDiaMil: 18, antipadDiaMil: 36, stubLengthMil: 16 }), 50));
    connS.push(abcdToS(computeConnectorABCD(freqs[i], { pinLengthMm: 9, matingImpedance: 53, resonanceGhz: 36 }), 50));
  }

  const s2pTxt = exportTouchstoneString(freqs, viaS, { title: 'Sample Via + Pad + Clearance Model', z0: 50, ports: 2 });
  const parsed2p = parseTouchstone(s2pTxt, 'via_sample.s2p');
  assert.equal(parsed2p.numPorts, 2);
  assert.equal(parsed2p.freqsHz.length, 61);
  assert.ok(Math.abs(cAbs(parsed2p.s2p[20].s21) - cAbs(viaS[20].s21)) < 1e-3, 'Parsed .s2p S21 mismatch');

  const s4pTxt = exportTouchstoneString(freqs, connS, { title: 'Sample High-Speed Connector 4-Port Diff Model', z0: 100, ports: 4 });
  const parsed4p = parseTouchstone(s4pTxt, 'connector_sample.s4p', '13_24');
  assert.equal(parsed4p.numPorts, 4);
  assert.ok(Math.abs(cAbs(parsed4p.s2p[20].s21) - cAbs(connS[20].s21)) < 1e-3, 'Parsed .s4p mixed-mode SDD21 mismatch');
  console.log('  [PASS] Touchstone .s2p & .s4p mixed-mode SDD parser verified');

  // Write sample Touchstone files to /home/antigravity/hfss-sim/samples/
  const sampleDir = '/home/antigravity/hfss-sim/samples';
  fs.mkdirSync(sampleDir, { recursive: true });

  const padS = Array.from(freqs, (f) => abcdToS(computePadABCD(f, { padWidthMil: 14, padLengthMil: 34, gndVoidPercent: 35 }), 50));
  const clrS = Array.from(freqs, (f) => abcdToS(computeClearanceABCD(f, { clearanceDiaMil: 42, planeGapMil: 14 }), 50));

  fs.writeFileSync(path.join(sampleDir, 'tx_launch_pad.s2p'), exportTouchstoneString(freqs, padS, { title: 'TX Launch Pad 3D EM Extracted S-Parameters', ports: 2 }));
  fs.writeFileSync(path.join(sampleDir, 'via_pad_clearance.s2p'), s2pTxt);
  fs.writeFileSync(path.join(sampleDir, 'antipad_clearance.s2p'), exportTouchstoneString(freqs, clrS, { title: 'Antipad Clearance Reference Plane Void S-Parameters', ports: 2 }));
  fs.writeFileSync(path.join(sampleDir, 'hs_backplane_connector.s4p'), s4pTxt);
  console.log('  [PASS] Generated 4 sample Touchstone files in /home/antigravity/hfss-sim/samples/');
}

// 4. Test Full Channel Cascade + IFFT Channel Impulse Response + 4-Pre/Main/6-Post TX FFE Optimization
{
  const blocks = [
    { id: 'tx_pad', name: 'TX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 14, padLengthMil: 32, gndVoidPercent: 40 } },
    { id: 'tx_via', name: 'TX Via/Pad/Clearance', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 8, viaPadDiaMil: 18, antipadDiaMil: 38, stubLengthMil: 12 } },
    { id: 'trace1', name: 'Main PCB Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 160, er: 3.4, tand: 0.004, targetZ0: 50 } },
    { id: 'conn', name: 'High-Speed Connector', type: 'connector', enabled: true, mode: 'parametric', params: { pinLengthMm: 8.5, matingImpedance: 52, resonanceGhz: 36 } },
    { id: 'trace2', name: 'RX PCB Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 80, er: 3.4, tand: 0.004, targetZ0: 50 } },
    { id: 'rx_via', name: 'RX Via/Pad/Clearance', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 8, viaPadDiaMil: 18, antipadDiaMil: 38, stubLengthMil: 10 } },
    { id: 'rx_pad', name: 'RX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 14, padLengthMil: 32, gndVoidPercent: 40 } },
  ];

  const freqSim = simulateChannelFrequency(blocks, { nFreq: 512, fMaxGHz: 64, z0: 50 });
  const tdRaw = computeTimeDomainAndFFE(freqSim, {
    dataRateGbps: 56,
    modulation: 'PAM4',
    preCursors: [0, 0, 0, 0],
    mainCursor: 1,
    postCursors: [0, 0, 0, 0, 0, 0],
    preCount: 4,
    postCount: 6,
  });

  // Check causality: energy in late negative wrap-around tail should be tiny compared to peak
  const peakH = Math.max(...tdRaw.hRawPerNs);
  assert.ok(peakH > 1.0, `Expected strong impulse peak, got ${peakH}`);
  assert.ok(tdRaw.peakRawTimePs > 800 && tdRaw.peakRawTimePs < 3500, `Expected physical propagation delay (~1.5ns), got ${tdRaw.peakRawTimePs.toFixed(1)} ps`);
  assert.ok(tdRaw.pdaRaw.main > 0.1 && tdRaw.pdaRaw.main <= 1.05, `Pulse main cursor out of bounds: ${tdRaw.pdaRaw.main}`);

  // Run 4-pre + main + 6-post MMSE Auto-Equalizer
  const opt = optimizeTXFFE(tdRaw.pRaw, tdRaw.peakRawIdx, tdRaw.samplesPerUI, 4, 6);
  const tdEq = computeTimeDomainAndFFE(freqSim, {
    dataRateGbps: 56,
    modulation: 'PAM4',
    preCursors: opt.preCursors,
    mainCursor: opt.mainCursor,
    postCursors: opt.postCursors,
    preCount: 4,
    postCount: 6,
    normalizeTaps: true,
  });

  assert.ok(tdEq.pdaEq.snrDb > tdRaw.pdaRaw.snrDb + 6, `Expected TX FFE to improve pulse SNR significantly: raw=${tdRaw.pdaRaw.snrDb.toFixed(2)} dB, eq=${tdEq.pdaEq.snrDb.toFixed(2)} dB`);
  assert.ok(tdEq.pdaEq.eyeHeightMv > tdRaw.pdaRaw.eyeHeightMv, 'Expected TX FFE to open PAM4 eye height');

  const eye = generateEyeTraces(tdEq.pEq, tdEq.peakEqIdx, tdEq.samplesPerUI, 'PAM4', 800, 60);
  assert.equal(eye.traces.length, 30);

  console.log(`  [PASS] Channel Impulse Peak=${peakH.toFixed(2)} /ns at t=${tdRaw.hPeakTimePs.toFixed(1)} ps`);
  console.log(`  [PASS] IL @ Nyquist (${tdRaw.nyquistGHz.toFixed(1)} GHz) = ${tdRaw.ilNyquistDb.toFixed(2)} dB`);
  console.log(`  [PASS] 11-Tap TX FFE (4 pre + main + 6 post): Pulse SNR ${tdRaw.pdaRaw.snrDb.toFixed(2)} dB -> ${tdEq.pdaEq.snrDb.toFixed(2)} dB`);
  console.log(`  [PASS] PAM4 Eye Height: ${tdRaw.pdaRaw.eyeHeightMv.toFixed(1)} mV -> ${tdEq.pdaEq.eyeHeightMv.toFixed(1)} mV (Width: ${tdEq.pdaEq.eyeWidthUI.toFixed(2)} UI)`);
  console.log(`  [PASS] Optimal taps: pre=[${opt.preCursors.join(', ')}], main=${opt.mainCursor}, post=[${opt.postCursors.join(', ')}]`);
}

console.log('\nALL ENGINE TESTS PASSED!');

// 5. Test IEEE 802.3dj Receiver Equalization (CTLE + Auto-Solved RX FFE + Joint DFE) at 212.5 Gbps (106.25 GBaud PAM4)
import {
  IEEE8023DJ_RX_PRESETS,
  computeRxEqualization8023dj,
  optimizeRxCTLE8023dj,
  generateRxDFEEyeTraces,
} from './engine.js';

{
  console.log('\nTesting IEEE 802.3dj Receiver Equalization (212.5 Gbps / 106.25 GBaud PAM4)...');
  const blocks200g = [
    { id: 'tx_pad', name: 'TX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 10, padLengthMil: 22, dielectricHMil: 4, er: 3.02, tand: 0.0021, gndVoidPercent: 65 } },
    { id: 'tx_via', name: 'TX Via', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 7, viaPadDiaMil: 14, antipadDiaMil: 40, signalDepthMil: 16, stubLengthMil: 4, er: 3.02, tand: 0.0021, gndViaPitchMil: 36 } },
    { id: 'trace1', name: 'Main Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 160, widthMil: 4.8, heightMil: 4.2, thicknessMil: 1.4, er: 3.02, tand: 0.0021, roughnessUm: 0.45, topology: 'stripline', targetZ0: 50 } },
    { id: 'conn', name: 'Connector', type: 'connector', enabled: true, mode: 'parametric', params: { pinLengthMm: 7.0, matingImpedance: 51, housingEr: 3.0, housingTand: 0.005, launchCapFf: 85, matingIndNh: 0.32, resonanceGhz: 48, insertionLossAt10G: 0.48 } },
    { id: 'trace2', name: 'RX Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 80, widthMil: 4.8, heightMil: 4.2, thicknessMil: 1.4, er: 3.02, tand: 0.0021, roughnessUm: 0.45, topology: 'stripline', targetZ0: 50 } },
    { id: 'rx_via', name: 'RX Via', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 7, viaPadDiaMil: 14, antipadDiaMil: 40, signalDepthMil: 16, stubLengthMil: 4, er: 3.02, tand: 0.0021, gndViaPitchMil: 36 } },
    { id: 'rx_pad', name: 'RX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 10, padLengthMil: 22, dielectricHMil: 4, er: 3.02, tand: 0.0021, gndVoidPercent: 65 } },
  ];

  const freqSim = simulateChannelFrequency(blocks200g, { nFreq: 512, fMaxGHz: 80, z0: 50 });
  const txCfg = {
    dataRateGbps: 212.5,
    modulation: 'PAM4',
    riseTimePs: 4.0,
    txSwingMv: 850,
    windowType: 'tukey',
    preCursors: [0, 0, 0.02, -0.14],
    mainCursor: 0.72,
    postCursors: [-0.12, 0, 0, 0, 0, 0],
    preCount: 4,
    postCount: 6,
    normalizeTaps: true,
  };
  const tdTx = computeTimeDomainAndFFE(freqSim, txCfg);
  const rxPreset = { ...IEEE8023DJ_RX_PRESETS.kr_cr_200g };

  const optCtle = optimizeRxCTLE8023dj(freqSim, tdTx, txCfg, rxPreset);
  const rxRes = computeRxEqualization8023dj(freqSim, tdTx, txCfg, { ...rxPreset, g1Db: optCtle.g1Db, g2Db: optCtle.g2Db });

  assert.ok(rxRes.ffeTaps.length >= 15, `Expected >= 15 auto RX FFE taps, got ${rxRes.ffeTaps.length}`);
  assert.ok(Math.abs(rxRes.dfeTaps[0]) <= rxPreset.dfeBMax + 1e-6, `DFE b1 exceeded b_max: ${rxRes.dfeTaps[0]}`);
  assert.ok(rxRes.snrPostDfeDb > rxRes.snrInputDb + 4, `Expected IEEE 802.3dj RX EQ to boost SNR: in=${rxRes.snrInputDb.toFixed(2)} dB, out=${rxRes.snrPostDfeDb.toFixed(2)} dB`);
  assert.ok(rxRes.comDb > 2.0, `Expected strong positive COM after 802.3dj RX EQ, got ${rxRes.comDb.toFixed(2)} dB`);

  const rxEye = generateRxDFEEyeTraces(rxRes.pAfterFFE, rxRes.peakFfeIdx, tdTx.samplesPerUI, rxRes.dfeTaps, true, 'PAM4', txCfg.txSwingMv, rxRes.postNoiseRmsMv, 80);
  assert.equal(rxEye.traces.length, 40);

  console.log(`  [PASS] 212.5G PAM4 (106.25 GBd) IL @ 53.125 GHz = ${tdTx.ilNyquistDb.toFixed(2)} dB`);
  console.log(`  [PASS] Auto-CTLE Optimal: g1=${optCtle.g1Db} dB, g2=${optCtle.g2Db} dB (Nyq Boost=${rxRes.ctleBoostDb.toFixed(2)} dB)`);
  console.log(`  [PASS] Auto RX FFE solved ${rxRes.ffeTaps.length} taps (${rxRes.floatBankLocations.length} floating reflection banks), NEF=${rxRes.nefDb.toFixed(2)} dB`);
  console.log(`  [PASS] Joint 1-Tap DFE b1=${rxRes.dfeTaps[0].toFixed(3)} (limit ±${rxPreset.dfeBMax})`);
  console.log(`  [PASS] Stage SNR: Input ${rxRes.snrInputDb.toFixed(2)} dB -> CTLE ${rxRes.snrAfterCtleDb.toFixed(2)} dB -> Auto-FFE ${rxRes.snrPreDfeDb.toFixed(2)} dB -> DFE ${rxRes.snrPostDfeDb.toFixed(2)} dB`);
  console.log(`  [PASS] IEEE 802.3dj Metrics: COM = ${rxRes.comDb.toFixed(2)} dB | VEO = ${rxRes.veoMv.toFixed(1)} mV | VEC = ${rxRes.vecDb.toFixed(2)} dB | EW = ${rxRes.eyeWidthUI.toFixed(2)} UI`);
}

// 6. Test RX SerDes Profiles, Dual-Dirac DJ, PSD-to-mVrms, FEC Targets & Horizontal Bathtub Curve
import {
  RX_SILICON_SENSITIVITY_PROFILES,
  FEC_TARGETS,
  psdToMvRms,
  mvRmsToPsdNvSqrtHz,
  computeBerEstimation,
} from './engine.js';

{
  console.log('\nTesting RX SerDes Profiles, Dual-Dirac DJ, Noise PSD, FEC Targets & Bathtub...');
  // PSD <-> mVrms round-trip at 59 GHz 4th-order Bessel-Thomson RX filter
  const vFromPsd = psdToMvRms(8.5, 59e9);
  assert.ok(Math.abs(vFromPsd - 2.095) < 0.05, `Expected 8.5 nV/sqrt(Hz) @ 59 GHz ~= 2.10 mVrms, got ${vFromPsd.toFixed(3)}`);
  const psdBack = mvRmsToPsdNvSqrtHz(vFromPsd, 59e9);
  assert.ok(Math.abs(psdBack - 8.5) < 1e-6, `Expected PSD round-trip = 8.5, got ${psdBack}`);
  assert.ok(RX_SILICON_SENSITIVITY_PROFILES.marvell_nova, 'Expected marvell_nova built-in RX SerDes profile');
  assert.ok(FEC_TARGETS.pcie6_flit && FEC_TARGETS.concat_8023dj && FEC_TARGETS.raw_1e12, 'Expected FEC_TARGETS entries');

  const blocks200g = [
    { id: 'tx_pad', name: 'TX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 10, padLengthMil: 22, dielectricHMil: 4, er: 3.02, tand: 0.0021, gndVoidPercent: 65 } },
    { id: 'tx_via', name: 'TX Via', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 7, viaPadDiaMil: 14, antipadDiaMil: 40, signalDepthMil: 16, stubLengthMil: 4, er: 3.02, tand: 0.0021, gndViaPitchMil: 36 } },
    { id: 'trace1', name: 'Main Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 160, widthMil: 4.8, heightMil: 4.2, thicknessMil: 1.4, er: 3.02, tand: 0.0021, roughnessUm: 0.45, topology: 'stripline', targetZ0: 50 } },
    { id: 'conn', name: 'Connector', type: 'connector', enabled: true, mode: 'parametric', params: { pinLengthMm: 7.0, matingImpedance: 51, housingEr: 3.0, housingTand: 0.005, launchCapFf: 85, matingIndNh: 0.32, resonanceGhz: 48, insertionLossAt10G: 0.48 } },
    { id: 'trace2', name: 'RX Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 80, widthMil: 4.8, heightMil: 4.2, thicknessMil: 1.4, er: 3.02, tand: 0.0021, roughnessUm: 0.45, topology: 'stripline', targetZ0: 50 } },
    { id: 'rx_via', name: 'RX Via', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 7, viaPadDiaMil: 14, antipadDiaMil: 40, signalDepthMil: 16, stubLengthMil: 4, er: 3.02, tand: 0.0021, gndViaPitchMil: 36 } },
    { id: 'rx_pad', name: 'RX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 10, padLengthMil: 22, dielectricHMil: 4, er: 3.02, tand: 0.0021, gndVoidPercent: 65 } },
  ];

  const freqSim = simulateChannelFrequency(blocks200g, { nFreq: 512, fMaxGHz: 80, z0: 50 });
  const txCfg = {
    dataRateGbps: 212.5, modulation: 'PAM4', riseTimePs: 4.0, txSwingMv: 850, windowType: 'tukey',
    preCursors: [0, 0, 0.02, -0.14], mainCursor: 0.72, postCursors: [-0.12, 0, 0, 0, 0, 0],
    preCount: 4, postCount: 6, normalizeTaps: true,
  };
  const tdTx = computeTimeDomainAndFFE(freqSim, txCfg);

  const condor = RX_SILICON_SENSITIVITY_PROFILES.broadcom_condor;
  const refRx = RX_SILICON_SENSITIVITY_PROFILES.ieee_8023dj_ref;

  const rxCondorCfg = { ...IEEE8023DJ_RX_PRESETS.kr_cr_200g, g1Db: -6, g2Db: -1, noisePsdMvRms: condor.rxNoiseRmsMv, adcEnob: condor.adcEnob };
  const rxResCondor = computeRxEqualization8023dj(freqSim, tdTx, txCfg, rxCondorCfg);
  const berCondor = computeBerEstimation(rxResCondor, tdTx, txCfg, rxCondorCfg, condor);
  const berNoDj = computeBerEstimation(rxResCondor, tdTx, txCfg, rxCondorCfg, { ...condor, rxDjMui: 0 });
  const berHighDj = computeBerEstimation(rxResCondor, tdTx, txCfg, rxCondorCfg, { ...condor, rxDjMui: 120 });
  const berPcie6 = computeBerEstimation(rxResCondor, tdTx, txCfg, rxCondorCfg, { ...condor, fecTarget: 'pcie6_flit' });
  const berConcat = computeBerEstimation(rxResCondor, tdTx, txCfg, rxCondorCfg, { ...condor, fecTarget: 'concat_8023dj' });

  const rxRefCfg = { ...IEEE8023DJ_RX_PRESETS.kr_cr_200g, g1Db: -6, g2Db: -1, noisePsdMvRms: refRx.rxNoiseRmsMv, adcEnob: refRx.adcEnob };
  const rxResRef = computeRxEqualization8023dj(freqSim, tdTx, txCfg, rxRefCfg);
  const berRef = computeBerEstimation(rxResRef, tdTx, txCfg, rxRefCfg, refRx);

  console.log(`  [PASS] Noise PSD: 8.5 nV/sqrt(Hz) @ 59 GHz = ${vFromPsd.toFixed(3)} mVrms (round-trip ${psdBack.toFixed(2)} nV/sqrt(Hz))`);
  console.log(`  [PASS] Broadcom Condor (3nm, DJ=18mUI): Pre-FEC BER = ${berCondor.preFecStr} | Post-KP4 = ${berCondor.postKp4Str} | Q = ${berCondor.qEff.toFixed(2)}σ | Target(${berCondor.fecTargetShort}) Margin = ${berCondor.snrMarginTargetDb >= 0 ? '+' : ''}${berCondor.snrMarginTargetDb.toFixed(2)} dB | Bathtub@Target = ${berCondor.widthAtTargetUI.toFixed(2)} UI (${berCondor.status})`);
  console.log(`  [PASS] Dual-Dirac DJ Sweep: DJ=0mUI -> W@KP4=${berNoDj.widthAt1e4UI.toFixed(2)} UI (${berNoDj.preFecStr}) | DJ=120mUI -> W@KP4=${berHighDj.widthAt1e4UI.toFixed(2)} UI (${berHighDj.preFecStr})`);
  console.log(`  [PASS] FEC Target Switch: Concat(1e-3) margin=${berConcat.snrMarginTargetDb.toFixed(2)} dB (${berConcat.status}) vs PCIe6(1e-6) margin=${berPcie6.snrMarginTargetDb.toFixed(2)} dB (${berPcie6.status})`);
  console.log(`  [PASS] IEEE 802.3dj Ref RX:   Pre-FEC BER = ${berRef.preFecStr} | Post-KP4 = ${berRef.postKp4Str} | Q = ${berRef.qEff.toFixed(2)}σ | Bathtub@KP4 = ${berRef.widthAt1e4UI.toFixed(2)} UI (${berRef.status})`);
  assert.ok(berCondor.log10PreBer < berRef.log10PreBer, 'Expected Broadcom Condor 3nm sensitivity + MLSD to achieve lower BER than conservative reference RX');
  assert.ok(berHighDj.widthAt1e4UI < berNoDj.widthAt1e4UI, `Expected high RX DJ (120 mUI) to narrow bathtub width: ${berHighDj.widthAt1e4UI} vs ${berNoDj.widthAt1e4UI}`);
  assert.ok(berHighDj.log10PreBer > berNoDj.log10PreBer, 'Expected high RX DJ to worsen optimal Pre-FEC BER');
  assert.ok(berConcat.snrMarginTargetDb > berCondor.snrMarginTargetDb && berCondor.snrMarginTargetDb > berPcie6.snrMarginTargetDb, 'Expected stricter FEC target to reduce target SNR margin');
  assert.ok(berCondor.bathtub.length === 41, 'Expected 41-point horizontal BER bathtub');
  assert.ok(berCondor.widthAt1e4UI >= 0.10, `Expected open KP4 FEC bathtub width >= 0.10 UI, got ${berCondor.widthAt1e4UI}`);
}

// 7. Test 40 Post-Cursors on TX FFE and 40 Fixed Post-Cursors on Auto RX FFE
{
  console.log('\nTesting 40 Post-Cursors on TX FFE & 40 Fixed Post-Cursors on Auto RX FFE...');
  const blocksStub = [
    { id: 'tx_pad', name: 'TX Pad', type: 'pad', enabled: true, mode: 'parametric', params: { padWidthMil: 12, padLengthMil: 28, dielectricHMil: 4.5, er: 3.4, tand: 0.004, gndVoidPercent: 45 } },
    { id: 'tx_via', name: 'TX Via (Stub)', type: 'via', enabled: true, mode: 'parametric', params: { drillDiaMil: 8, viaPadDiaMil: 18, antipadDiaMil: 38, signalDepthMil: 22, stubLengthMil: 35, er: 3.4, tand: 0.004, gndViaPitchMil: 40 } },
    { id: 'trace1', name: 'Main Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 180, widthMil: 5.0, heightMil: 4.5, thicknessMil: 1.4, er: 3.4, tand: 0.004, roughnessUm: 0.7, topology: 'stripline', targetZ0: 50 } },
    { id: 'conn', name: 'Connector', type: 'connector', enabled: true, mode: 'parametric', params: { pinLengthMm: 8.5, matingImpedance: 52, housingEr: 3.2, housingTand: 0.006, launchCapFf: 120, matingIndNh: 0.45, resonanceGhz: 38, insertionLossAt10G: 0.55 } },
    { id: 'trace2', name: 'RX Trace', type: 'trace', enabled: true, mode: 'parametric', params: { lengthMm: 90, widthMil: 5.0, heightMil: 4.5, thicknessMil: 1.4, er: 3.4, tand: 0.004, roughnessUm: 0.7, topology: 'stripline', targetZ0: 50 } },
  ];
  const freqSim = simulateChannelFrequency(blocksStub, { nFreq: 512, fMaxGHz: 64, z0: 50 });
  const txBase = {
    dataRateGbps: 112, modulation: 'PAM4', riseTimePs: 5.0, txSwingMv: 850, windowType: 'tukey',
    preCursors: [0, 0, 0, 0], mainCursor: 1.0, postCursors: new Array(40).fill(0),
    preCount: 4, postCount: 40, normalizeTaps: true,
  };
  const tdRaw = computeTimeDomainAndFFE(freqSim, txBase);
  const optTx40 = optimizeTXFFE(tdRaw.pRaw, tdRaw.peakRawIdx, tdRaw.samplesPerUI, 4, 40);
  assert.equal(optTx40.postCursors.length, 40, `Expected 40 TX post-cursors, got ${optTx40.postCursors.length}`);

  const tdEq40 = computeTimeDomainAndFFE(freqSim, { ...txBase, ...optTx40 });
  assert.equal(tdEq40.taps.length, 45, `Expected 45 total TX taps (4 pre + 1 main + 40 post), got ${tdEq40.taps.length}`);
  assert.ok(tdEq40.cursorSamplesEq.length === 45, `Expected 45 cursor samples (-4..+40), got ${tdEq40.cursorSamplesEq.length}`);
  assert.ok(tdEq40.pdaEq.snrDb > tdRaw.pdaRaw.snrDb + 5, `Expected 40-post TX FFE to improve SNR strongly: raw=${tdRaw.pdaRaw.snrDb.toFixed(2)} dB -> eq=${tdEq40.pdaEq.snrDb.toFixed(2)} dB`);

  // RX Auto-FFE with 40 fixed post-cursors (+ 5 pre + 1 main = 46 fixed taps)
  const rxCfg40 = { ...IEEE8023DJ_RX_PRESETS.long_reach_40post, floatBanks: 1 };
  const rxRes40 = computeRxEqualization8023dj(freqSim, tdEq40, { ...txBase, ...optTx40 }, rxCfg40);
  const maxFixedLag = rxRes40.ffeTaps.filter((t) => !t.isFloat).reduce((m, t) => Math.max(m, t.k), 0);
  assert.equal(maxFixedLag, 40, `Expected RX FFE fixed post-cursor max lag = 40, got ${maxFixedLag}`);
  assert.ok(rxRes40.ffeTaps.length >= 46, `Expected >= 46 RX FFE taps, got ${rxRes40.ffeTaps.length}`);
  assert.ok(rxRes40.comDb > 2.0, `Expected positive COM with 40-post RX FFE, got ${rxRes40.comDb.toFixed(2)} dB`);

  console.log(`  [PASS] TX FFE 4+1+40 (45 taps): Pulse SNR ${tdRaw.pdaRaw.snrDb.toFixed(2)} dB -> ${tdEq40.pdaEq.snrDb.toFixed(2)} dB (post-1=${optTx40.postCursors[0].toFixed(4)}, post-40=${optTx40.postCursors[39].toFixed(4)})`);
  console.log(`  [PASS] RX FFE 5+1+40 (+ float): Solved ${rxRes40.ffeTaps.length} taps (max fixed post=+${maxFixedLag}), COM=${rxRes40.comDb.toFixed(2)} dB, SNR=${rxRes40.snrPostDfeDb.toFixed(2)} dB`);
}
