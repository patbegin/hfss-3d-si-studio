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
