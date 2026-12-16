/**
 * HFSS-Class 3D High-Speed Electromagnetic & Channel Simulation Engine
 *
 * Implements:
 * - Causal Djordjevic-Sarkar dielectric & Huray/Hammerstad rough-copper RLGC solver
 * - Parametric 3D EM discontinuity models: Launch Pad, Via + Via Pad + Antipad Clearance + Stub,
 *   Reference Plane Clearance, Differential/SE Trace, and High-Speed Connector
 * - Standards-compliant Touchstone (.s1p, .s2p, .s4p) parser & 4-port mixed-mode SDD converter
 * - Exact Wave Transfer (T-matrix / ABCD) multi-stage channel cascading
 * - Radix-2 IFFT Channel Impulse Response h(t), Single-Bit Pulse Response p(t), and TDR Z(t)
 * - TX Feed-Forward Equalizer (FFE): up to 4 pre-cursors + main + up to 6 post-cursors + MMSE solver
 * - Statistical & PRBS Eye Diagram (NRZ / PAM4) analyzer
 */

export const C0 = 2.99792458e8;
export const MU0 = 4 * Math.PI * 1e-7;
export const EPS0 = 8.854187817e-12;

// ---------------- Complex Arithmetic ----------------
export const C = (re, im = 0) => ({ re, im });
export const cAdd = (a, b) => ({ re: a.re + b.re, im: a.im + b.im });
export const cSub = (a, b) => ({ re: a.re - b.re, im: a.im - b.im });
export const cMul = (a, b) => ({ re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re });
export const cDiv = (a, b) => {
  const d = b.re * b.re + b.im * b.im;
  if (d < 1e-30) return { re: 0, im: 0 };
  return { re: (a.re * b.re + a.im * b.im) / d, im: (a.im * b.re - a.re * b.im) / d };
};
export const cScale = (a, s) => ({ re: a.re * s, im: a.im * s });
export const cConj = (a) => ({ re: a.re, im: -a.im });
export const cAbs = (a) => Math.hypot(a.re, a.im);
export const cArg = (a) => Math.atan2(a.im, a.re);
export const cExp = (a) => {
  const e = Math.exp(Math.max(-60, Math.min(60, a.re)));
  return { re: e * Math.cos(a.im), im: e * Math.sin(a.im) };
};
export const cSqrt = (a) => {
  const r = Math.hypot(a.re, a.im);
  const t = Math.atan2(a.im, a.re) * 0.5;
  const sr = Math.sqrt(r);
  return { re: sr * Math.cos(t), im: sr * Math.sin(t) };
};
export const cCosh = (a) => {
  const ep = cExp(a);
  const em = cExp(C(-a.re, -a.im));
  return cScale(cAdd(ep, em), 0.5);
};
export const cSinh = (a) => {
  const ep = cExp(a);
  const em = cExp(C(-a.re, -a.im));
  return cScale(cSub(ep, em), 0.5);
};
export const cTanh = (a) => cDiv(cSinh(a), cCosh(a));
export const cLn = (a) => ({ re: Math.log(Math.max(1e-30, Math.hypot(a.re, a.im))), im: Math.atan2(a.im, a.re) });
export const toDB = (mag) => 20 * Math.log10(Math.max(1e-9, mag));

// ---------------- 2x2 Matrix Helpers ----------------
export function mat2Mul(M1, M2) {
  return [
    [cAdd(cMul(M1[0][0], M2[0][0]), cMul(M1[0][1], M2[1][0])), cAdd(cMul(M1[0][0], M2[0][1]), cMul(M1[0][1], M2[1][1]))],
    [cAdd(cMul(M1[1][0], M2[0][0]), cMul(M1[1][1], M2[1][0])), cAdd(cMul(M1[1][0], M2[0][1]), cMul(M1[1][1], M2[1][1]))],
  ];
}

export function abcdIdentity() {
  return [[C(1, 0), C(0, 0)], [C(0, 0), C(1, 0)]];
}

export function abcdSeriesZ(Z) {
  return [[C(1, 0), Z], [C(0, 0), C(1, 0)]];
}

export function abcdShuntY(Y) {
  return [[C(1, 0), C(0, 0)], [Y, C(1, 0)]];
}

export function abcdToS(M, Z0 = 50) {
  const A = M[0][0], B = M[0][1], Cm = M[1][0], D = M[1][1];
  const B_Z0 = cScale(B, 1 / Z0);
  const C_Z0 = cScale(Cm, Z0);
  const denom = cAdd(cAdd(A, B_Z0), cAdd(C_Z0, D));
  const det = cSub(cMul(A, D), cMul(B, Cm));

  const s11 = cDiv(cSub(cAdd(A, B_Z0), cAdd(C_Z0, D)), denom);
  const s12 = cDiv(cScale(det, 2), denom);
  const s21 = cDiv(C(2, 0), denom);
  const s22 = cDiv(cSub(cAdd(cScale(A, -1), B_Z0), cSub(C_Z0, D)), denom);
  return { s11, s12, s21, s22 };
}

export function sToAbcd(S, Z0 = 50) {
  const { s11, s12, s21, s22 } = S;
  const one = C(1, 0);
  const twoS21 = cScale(s21, 2);
  // Safeguard near-zero S21 (deep notch)
  const safeDen = cAbs(twoS21) < 1e-12 ? C(1e-12, 0) : twoS21;
  const s12s21 = cMul(s12, s21);

  const A = cDiv(cAdd(cMul(cAdd(one, s11), cSub(one, s22)), s12s21), safeDen);
  const B = cScale(cDiv(cSub(cMul(cAdd(one, s11), cAdd(one, s22)), s12s21), safeDen), Z0);
  const Cm = cScale(cDiv(cSub(cMul(cSub(one, s11), cSub(one, s22)), s12s21), safeDen), 1 / Z0);
  const D = cDiv(cAdd(cMul(cSub(one, s11), cAdd(one, s22)), s12s21), safeDen);
  return [[A, B], [Cm, D]];
}

// ---------------- Causal Dielectric (Djordjevic-Sarkar) ----------------
export function djordjevicSarkarEps(f, er10G, tand10G) {
  const f0 = 10e9;
  const f1 = 1e4;
  const f2 = 1e12;
  const denomLog = Math.log(f2 / f1);
  // Match loss tangent at f0 = 10 GHz
  const deltaEps = (er10G * tand10G * denomLog) / (Math.PI * 0.5);
  const logTermAtF0 = Math.log(f2 / f0);
  const epsInf = er10G - (deltaEps / denomLog) * logTermAtF0;

  const num = C(f2, f);
  const den = C(f1, f);
  const lnRatio = cLn(cDiv(num, den));
  const epsComplex = cAdd(C(epsInf, 0), cScale(lnRatio, deltaEps / denomLog));
  // Real part >= 1, imag part <= 0 (for exp(+jwt) convention, eps = eps' - j eps'')
  return { er: Math.max(1.0, epsComplex.re), ei: Math.max(0, -epsComplex.im) };
}

// ---------------- Material Presets ----------------
export const SUBSTRATE_MATERIALS = {
  fr4: { name: 'FR-4 Standard', er: 4.2, tand: 0.018, roughnessUm: 1.8, color: '#2d5a3d' },
  megtron6: { name: 'Panasonic Megtron-6', er: 3.4, tand: 0.004, roughnessUm: 0.8, color: '#1f4e5f' },
  rogers4350b: { name: 'Rogers RO4350B', er: 3.48, tand: 0.0037, roughnessUm: 0.6, color: '#5c4d3c' },
  tachyon100g: { name: 'Isola Tachyon 100G', er: 3.02, tand: 0.0021, roughnessUm: 0.45, color: '#2b3d54' },
};

// ---------------- 3D Parametric EM Models ----------------

/**
 * Compute quasi-3D causal Transmission Line ABCD matrix (microstrip or stripline)
 */
export function computeTraceABCD(f, params, Z0Ref = 50) {
  const {
    lengthMm = 120,
    widthMil = 5.0,
    heightMil = 4.5,
    thicknessMil = 1.4,
    er = 3.4,
    tand = 0.004,
    roughnessUm = 0.8,
    topology = 'stripline', // 'microstrip' | 'stripline'
    targetZ0 = 50,
    isDiff = false,
  } = params;

  const L = Math.max(0.001, lengthMm) * 1e-3;
  const w = Math.max(1, widthMil) * 25.4e-6;
  const h = Math.max(1, heightMil) * 25.4e-6;
  const t = Math.max(0.3, thicknessMil) * 25.4e-6;
  const sigma = 5.8e7; // Copper S/m

  const { er: erF, ei: eiF } = djordjevicSarkarEps(f, er, tand);
  const tandF = eiF / Math.max(1, erF);

  // Geometric impedance (Hammerstad / IPC-2141 approximate)
  let epsEff = erF;
  let zGeom = targetZ0;
  if (topology === 'microstrip') {
    const u = w / h;
    epsEff = (erF + 1) / 2 + ((erF - 1) / 2) * Math.pow(1 + 12 / Math.max(0.1, u), -0.5);
    zGeom = u <= 1
      ? (60 / Math.sqrt(epsEff)) * Math.log(8 / u + 0.25 * u)
      : (120 * Math.PI) / (Math.sqrt(epsEff) * (u + 1.393 + 0.667 * Math.log(u + 1.444)));
  } else {
    // Symmetric stripline
    epsEff = erF;
    const b = 2 * h + t;
    const wEff = w + (t / Math.PI) * (1 + Math.log((2 * b) / t));
    zGeom = (60 / Math.sqrt(epsEff)) * Math.log((4 * b) / (Math.PI * Math.max(1e-6, 0.67 * Math.PI * (0.8 * wEff + t))));
  }
  // Blend slightly with user targetZ0 if specified cleanly, or use pure geometry when targetZ0 == 0
  const ZcReal = targetZ0 > 0 ? targetZ0 : Math.max(15, Math.min(140, zGeom));

  if (f < 1) {
    const Rdc = L / (sigma * w * t);
    return abcdSeriesZ(C(Rdc, 0));
  }

  const omega = 2 * Math.PI * f;
  const deltaS = Math.sqrt(2 / (omega * MU0 * sigma));
  const rq = roughnessUm * 1e-6;
  // Hammerstad-Jensen / Huray-like roughness factor
  const kSR = 1 + (2 / Math.PI) * Math.atan(1.4 * Math.pow(rq / Math.max(1e-12, deltaS), 2));

  // Conductor resistance per unit length (DC + Skin effect with roughness)
  const rDC = 1 / (sigma * w * t);
  const rAC = (kSR / (sigma * deltaS * (2 * (w + t))));
  const R = Math.sqrt(rDC * rDC + rAC * rAC) * (isDiff ? 1.1 : 1.0);

  // Inductance & Capacitance per unit length from ZcReal and epsEff
  const vPhase = C0 / Math.sqrt(epsEff);
  const Lpul = ZcReal / vPhase;
  const Cpul = 1 / (ZcReal * vPhase);
  const Gpul = omega * Cpul * tandF;

  // Internal inductance contribution from skin effect
  const Linternal = rAC / omega;
  const Zs = C(R, omega * (Lpul + Linternal));
  const Yp = C(Gpul, omega * Cpul);

  const gamma = cSqrt(cMul(Zs, Yp));
  const Zc = cSqrt(cDiv(Zs, Yp));
  const gL = cScale(gamma, L);

  const A = cCosh(gL);
  const sh = cSinh(gL);
  const B = cMul(Zc, sh);
  const Cm = cDiv(sh, Zc);
  return [[A, B], [Cm, A]];
}

/**
 * 3D PCB Launch Pad / SMD Pad EM model
 */
export function computePadABCD(f, params) {
  const {
    padWidthMil = 14,
    padLengthMil = 32,
    dielectricHMil = 4.5,
    er = 3.4,
    tand = 0.004,
    gndVoidPercent = 40, // 0..100% ground cutout under pad
  } = params;

  const w = padWidthMil * 25.4e-6;
  const l = padLengthMil * 25.4e-6;
  const h = dielectricHMil * 25.4e-6;
  const { er: erF, ei: eiF } = djordjevicSarkarEps(f, er, tand);
  const tandF = eiF / Math.max(1, erF);

  // Parallel plate + fringing capacitance reduced by ground cutout void
  const voidFactor = 1 - 0.72 * (Math.max(0, Math.min(100, gndVoidPercent)) / 100);
  const area = w * l;
  const perim = 2 * (w + l);
  const Cpad = Math.max(0.01e-12, EPS0 * erF * (area / h + 0.35 * perim) * voidFactor);
  // Series pad inductance
  const Lpad = Math.max(0.02e-9, (MU0 * h * l) / Math.max(1e-6, w + 2 * h));

  const omega = 2 * Math.PI * f;
  const Yhalf = C(omega * (Cpad * 0.5) * tandF, omega * (Cpad * 0.5));
  const Zser = C(0.02 + 1e-6 * Math.sqrt(f), omega * Lpad);

  return mat2Mul(mat2Mul(abcdShuntY(Yhalf), abcdSeriesZ(Zser)), abcdShuntY(Yhalf));
}

/**
 * 3D Via + Via Pad + Clearance (Antipad) + Stub EM model
 */
export function computeViaABCD(f, params) {
  const {
    drillDiaMil = 8,
    viaPadDiaMil = 18,
    antipadDiaMil = 36, // Clearance diameter in GND planes
    boardThickMil = 62,
    signalDepthMil = 22,
    stubLengthMil = 14, // Remaining stub after backdrill
    er = 3.4,
    tand = 0.004,
    gndViaPitchMil = 40,
    numPlaneCrossings = 4,
  } = params;

  const rDrill = Math.max(2, drillDiaMil) * 0.5 * 25.4e-6;
  const rPad = Math.max(drillDiaMil + 2, viaPadDiaMil) * 0.5 * 25.4e-6;
  const rAnti = Math.max(viaPadDiaMil + 4, antipadDiaMil) * 0.5 * 25.4e-6;
  const hSig = Math.max(4, signalDepthMil) * 25.4e-6;
  const lStub = Math.max(0, stubLengthMil) * 25.4e-6;
  const pitch = Math.max(antipadDiaMil, gndViaPitchMil) * 25.4e-6;

  const { er: erF, ei: eiF } = djordjevicSarkarEps(f, er, tand);
  const tandF = eiF / Math.max(1, erF);
  const omega = 2 * Math.PI * f;

  // Barrel coaxial-like inductance (affected by return ground via pitch)
  const Lvia = (MU0 * hSig / (2 * Math.PI)) * Math.log(Math.max(1.5, pitch / rDrill));

  // Via Pad + Clearance (Antipad) capacitance:
  // Smaller antipad clearance => higher capacitance (capacitive TDR dip)
  // Larger antipad clearance => lower capacitance (more inductive)
  const clearanceRatio = Math.max(1.08, rAnti / rPad);
  const Cplane = (2 * Math.PI * EPS0 * erF * (4 * 25.4e-6) / Math.log(clearanceRatio)) * Math.max(1, numPlaneCrossings * 0.35);
  const Cpad = 1.41 * EPS0 * erF * (2 * rPad) * (1 / Math.max(0.25, (rAnti - rPad) / rPad));
  const Ctotal = Math.min(1.8e-12, Math.max(0.03e-12, (Cplane + Cpad) * 0.45));

  // Resistance of plated barrel (exact DC + skin effect)
  const sigma = 5.8e7;
  const deltaS = f > 1 ? Math.sqrt(2 / (omega * MU0 * sigma)) : 1e-3;
  const platingThick = 25e-6; // 1 mil copper plating
  const effThick = Math.min(platingThick, deltaS);
  const Rbarrel = Math.min(2.0, hSig / (sigma * 2 * Math.PI * rDrill * effThick));

  const Yhalf = C(omega * (Ctotal * 0.5) * tandF, omega * (Ctotal * 0.5));
  const Zbarrel = C(Rbarrel, omega * Lvia);

  let M = mat2Mul(mat2Mul(abcdShuntY(Yhalf), abcdSeriesZ(Zbarrel)), abcdShuntY(Yhalf));

  // Open-circuited via stub transmission line shunt admittance
  if (lStub > 1e-6 && f > 0) {
    const Zstub = (60 / Math.sqrt(erF)) * Math.log(Math.max(1.3, rAnti / rDrill));
    const beta = (omega * Math.sqrt(erF)) / C0;
    const alpha = 0.5 * beta * tandF + (2e-5 * Math.sqrt(f)) / Math.max(10, Zstub);
    const gL = C(alpha * lStub, beta * lStub);
    // Input admittance of open stub: Y_in = (1/Zstub) * tanh(gamma * lStub)
    const Ystub = cScale(cTanh(gL), 1 / Math.max(12, Zstub));
    M = mat2Mul(M, abcdShuntY(Ystub));
  }

  return M;
}

/**
 * Standalone Clearance / Antipad / Reference Plane Split discontinuity model
 */
export function computeClearanceABCD(f, params) {
  const {
    clearanceDiaMil = 38,
    planeGapMil = 12,
    er = 3.4,
    tand = 0.004,
  } = params;

  const omega = 2 * Math.PI * f;
  const { er: erF, ei: eiF } = djordjevicSarkarEps(f, er, tand);
  const tandF = eiF / Math.max(1, erF);

  // Larger clearance/void increases return-path loop inductance and lowers shunt capacitance
  const Lloop = (0.04 + 0.0045 * clearanceDiaMil + 0.008 * planeGapMil) * 1e-9;
  const Cfringe = Math.max(0.015, 0.22 - 0.0025 * clearanceDiaMil) * 1e-12 * (erF / 3.4);

  const Zs = C(0.015 + 0.8e-6 * Math.sqrt(f), omega * Lloop);
  const Yp = C(omega * Cfringe * 0.5 * tandF, omega * Cfringe * 0.5);

  return mat2Mul(mat2Mul(abcdShuntY(Yp), abcdSeriesZ(Zs)), abcdShuntY(Yp));
}

/**
 * Parametric High-Speed Connector EM Model (e.g., Backplane / Mezzanine / QSFP)
 */
export function computeConnectorABCD(f, params) {
  const {
    pinLengthMm = 8.5,
    matingImpedance = 52, // slightly inductive or capacitive mating zone
    housingEr = 3.1,
    housingTand = 0.006,
    launchCapFf = 110,
    matingIndNh = 0.42,
    resonanceGhz = 34,
    insertionLossAt10G = 0.65,
  } = params;

  const omega = 2 * Math.PI * f;
  const { er: erF, ei: eiF } = djordjevicSarkarEps(f, housingEr, housingTand);
  const tandF = eiF / Math.max(1, erF);

  // Section 1: Launch pin capacitance
  const Cl = launchCapFf * 1e-15;
  const Ylaunch = C(omega * Cl * tandF, omega * Cl);

  // Section 2: Mating transmission section
  const L = pinLengthMm * 1e-3;
  const beta = (omega * Math.sqrt(erF)) / C0;
  // Scale conductor + dielectric loss to hit insertionLossAt10G
  const alpha10G = (insertionLossAt10G / 8.686) / Math.max(1e-4, L);
  const alpha = f > 0 ? alpha10G * Math.sqrt(f / 10e9) * 0.7 + 0.5 * beta * tandF : 0;
  const gL = C(alpha * L, beta * L);
  const Zc = C(matingImpedance, 0);
  const Mline = [[cCosh(gL), cMul(Zc, cSinh(gL))], [cDiv(cSinh(gL), Zc), cCosh(gL)]];

  // Section 3: Contact wipe inductance + high-freq pin resonance notch
  const Lm = matingIndNh * 1e-9;
  const Zind = C(0.05 + 2.5e-6 * Math.sqrt(f), omega * Lm);

  let M = mat2Mul(abcdShuntY(Ylaunch), Mline);
  M = mat2Mul(M, abcdSeriesZ(Zind));
  M = mat2Mul(M, abcdShuntY(Ylaunch));

  // Optional subtle internal cavity/pin-pair resonance near resonanceGhz
  if (resonanceGhz > 2 && f > 0) {
    const fRes = resonanceGhz * 1e9;
    const Q = 18;
    const ratio = f / fRes - fRes / f;
    // Small coupled shunt resonator admittance
    const Zres = C(140, 140 * Q * ratio);
    const Yres = cDiv(C(1, 0), Zres);
    M = mat2Mul(M, abcdShuntY(Yres));
  }
  return M;
}

// ---------------- Touchstone (.s1p / .s2p / .s4p) Parser ----------------

/**
 * Parse Touchstone v1/v2 file (.s1p, .s2p, .s4p)
 * Returns: { numPorts, z0, freqsHz: Float64Array, s2p: Array<{s11,s12,s21,s22}>, rawPorts, meta }
 */
export function parseTouchstone(text, filename = 'model.s2p', diffPortOrder = '13_24', tsMode = 'diff') {
  const lines = text.split(/\r?\n/);
  let freqUnit = 1e9; // default GHz
  let format = 'MA';  // default MA
  let z0 = 50;
  let numPorts = 2;

  const extMatch = filename.toLowerCase().match(/\.s(\d+)p$/);
  if (extMatch) numPorts = parseInt(extMatch[1], 10);

  const tokens = [];
  for (const rawLine of lines) {
    // Strip comments after '!'
    const commentIdx = rawLine.indexOf('!');
    const line = (commentIdx >= 0 ? rawLine.slice(0, commentIdx) : rawLine).trim();
    if (!line) continue;

    if (line.startsWith('#')) {
      const parts = line.slice(1).trim().toUpperCase().split(/\s+/);
      for (let i = 0; i < parts.length; i++) {
        const p = parts[i];
        if (p === 'HZ') freqUnit = 1;
        else if (p === 'KHZ') freqUnit = 1e3;
        else if (p === 'MHZ') freqUnit = 1e6;
        else if (p === 'GHZ') freqUnit = 1e9;
        else if (p === 'RI' || p === 'MA' || p === 'DB') format = p;
        else if (p === 'R' && i + 1 < parts.length) {
          const parsedZ0 = parseFloat(parts[i + 1]);
          if (Number.isFinite(parsedZ0) && parsedZ0 > 0) z0 = parsedZ0;
          i++;
        }
      }
      continue;
    }

    // Touchstone v2 metadata keywords
    if (line.startsWith('[')) {
      const mPorts = line.match(/\[Number of Ports\]\s+(\d+)/i);
      if (mPorts) numPorts = parseInt(mPorts[1], 10);
      continue;
    }

    const nums = line.split(/\s+/);
    for (const n of nums) {
      const val = parseFloat(n);
      if (Number.isFinite(val)) tokens.push(val);
    }
  }

  // Convert pair (v1, v2) to complex according to format
  const pairToComplex = (v1, v2) => {
    if (format === 'RI') return C(v1, v2);
    if (format === 'MA') {
      const rad = (v2 * Math.PI) / 180;
      return C(v1 * Math.cos(rad), v1 * Math.sin(rad));
    }
    // DB
    const mag = Math.pow(10, v1 / 20);
    const rad = (v2 * Math.PI) / 180;
    return C(mag * Math.cos(rad), mag * Math.sin(rad));
  };

  // Auto-detect port count if extension didn't specify
  if (!extMatch && tokens.length > 0) {
    if (tokens.length % 33 === 0) numPorts = 4;
    else if (tokens.length % 9 === 0) numPorts = 2;
    else if (tokens.length % 3 === 0) numPorts = 1;
  }

  const valuesPerFreq = 1 + 2 * numPorts * numPorts;
  const nPts = Math.floor(tokens.length / valuesPerFreq);
  if (nPts < 2) {
    throw new Error(`Invalid Touchstone file "${filename}": found ${nPts} frequency points (need >= 2, expected ${valuesPerFreq} numbers/point for ${numPorts}-port).`);
  }

  const freqsHz = new Float64Array(nPts);
  const s2p = new Array(nPts);

  for (let i = 0; i < nPts; i++) {
    const base = i * valuesPerFreq;
    freqsHz[i] = tokens[base] * freqUnit;

    if (numPorts === 1) {
      const s11 = pairToComplex(tokens[base + 1], tokens[base + 2]);
      // Convert 1-port shunt impedance reflection to 2-port pass-through shunt block
      // Y_shunt = (1/Z0) * (1 - S11)/(1 + S11)
      const one = C(1, 0);
      const yNorm = cDiv(cSub(one, s11), cAdd(one, s11));
      const M = abcdShuntY(cScale(yNorm, 1 / z0));
      s2p[i] = abcdToS(M, z0);
    } else if (numPorts === 2) {
      // Touchstone 2-port order: S11, S21, S12, S22
      const s11 = pairToComplex(tokens[base + 1], tokens[base + 2]);
      const s21 = pairToComplex(tokens[base + 3], tokens[base + 4]);
      const s12 = pairToComplex(tokens[base + 5], tokens[base + 6]);
      const s22 = pairToComplex(tokens[base + 7], tokens[base + 8]);
      s2p[i] = { s11, s12, s21, s22 };
    } else if (numPorts === 4) {
      // Touchstone 4-port row-major: S11 S12 S13 S14 / S21 S22 S23 S24 / S31... / S41...
      const S = Array.from({ length: 4 }, () => new Array(4));
      let ptr = base + 1;
      for (let r = 0; r < 4; r++) {
        for (let col = 0; col < 4; col++) {
          S[r][col] = pairToComplex(tokens[ptr], tokens[ptr + 1]);
          ptr += 2;
        }
      }
      if (tsMode === 'se') {
        // Single-ended 2-port view (Port 1 -> Port 2)
        s2p[i] = {
          s11: S[0][0],
          s12: S[0][1],
          s21: S[1][0],
          s22: S[1][1],
        };
      } else {
        // Mixed-mode differential conversion SDD
        // diffPortOrder === '13_24': Diff Port 1 = (P1, P3), Diff Port 2 = (P2, P4)
        // diffPortOrder === '12_34': Diff Port 1 = (P1, P2), Diff Port 2 = (P3, P4)
        const [p1p, p1n, p2p, p2n] = diffPortOrder === '12_34' ? [0, 1, 2, 3] : [0, 2, 1, 3];
        const mix = (a, b, c, d) => cScale(cAdd(cSub(S[a][c], S[a][d]), cSub(S[b][d], S[b][c])), 0.5);
        s2p[i] = {
          s11: mix(p1p, p1n, p1p, p1n),
          s12: mix(p1p, p1n, p2p, p2n),
          s21: mix(p2p, p2n, p1p, p1n),
          s22: mix(p2p, p2n, p2p, p2n),
        };
      }
    } else {
      throw new Error(`Unsupported port count (${numPorts}). Supported: .s1p, .s2p, .s4p.`);
    }
  }

  return {
    filename,
    numPorts,
    z0: numPorts === 4 && tsMode !== 'se' ? z0 * 2 : z0,
    seZ0: z0,
    format,
    freqUnit,
    freqsHz,
    s2p,
    fMinHz: freqsHz[0],
    fMaxHz: freqsHz[nPts - 1],
    diffPortOrder,
    tsMode,
  };
}

/**
 * Interpolate a parsed Touchstone dataset at arbitrary frequency f (Hz)
 */
export function evalTouchstoneAt(ts, f) {
  const { freqsHz, s2p } = ts;
  const n = freqsHz.length;

  const interpComplex = (a, b, t) => {
    // Polar (magnitude + unwrapped phase) interpolation preserves passive loss smoothness
    const ma = cAbs(a), mb = cAbs(b);
    let pa = cArg(a), pb = cArg(b);
    let dp = pb - pa;
    if (dp > Math.PI) dp -= 2 * Math.PI;
    if (dp < -Math.PI) dp += 2 * Math.PI;
    const m = ma + (mb - ma) * t;
    const p = pa + dp * t;
    return C(m * Math.cos(p), m * Math.sin(p));
  };

  if (f <= freqsHz[0]) {
    if (f === 0 && freqsHz[0] > 0) {
      // Smooth causal DC extrapolation: real magnitude, zero phase
      const s0 = s2p[0];
      return {
        s11: C(s0.s11.re, 0),
        s12: C(Math.min(1, cAbs(s0.s12)), 0),
        s21: C(Math.min(1, cAbs(s0.s21)), 0),
        s22: C(s0.s22.re, 0),
      };
    }
    return s2p[0];
  }
  if (f >= freqsHz[n - 1]) {
    // Gentle passive roll-off extrapolation beyond table max frequency
    const last = s2p[n - 1];
    const prev = s2p[Math.max(0, n - 2)];
    const df = Math.max(1, freqsHz[n - 1] - freqsHz[Math.max(0, n - 2)]);
    const extra = f - freqsHz[n - 1];
    const attenSlope = Math.max(0, (Math.log(Math.max(1e-6, cAbs(prev.s21))) - Math.log(Math.max(1e-6, cAbs(last.s21)))) / df);
    let dPhi = cArg(last.s21) - cArg(prev.s21);
    if (dPhi > Math.PI) dPhi -= 2 * Math.PI;
    if (dPhi < -Math.PI) dPhi += 2 * Math.PI;
    const phiSlope = dPhi / df;
    const scale = Math.exp(-Math.min(12, attenSlope * extra));
    const phaseShift = C(Math.cos(phiSlope * extra), Math.sin(phiSlope * extra));
    return {
      s11: last.s11,
      s22: last.s22,
      s21: cScale(cMul(last.s21, phaseShift), scale),
      s12: cScale(cMul(last.s12, phaseShift), scale),
    };
  }

  // Binary search
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (freqsHz[mid] <= f) lo = mid;
    else hi = mid;
  }
  const t = (f - freqsHz[lo]) / Math.max(1e-9, freqsHz[hi] - freqsHz[lo]);
  const a = s2p[lo], b = s2p[hi];
  return {
    s11: interpComplex(a.s11, b.s11, t),
    s12: interpComplex(a.s12, b.s12, t),
    s21: interpComplex(a.s21, b.s21, t),
    s22: interpComplex(a.s22, b.s22, t),
  };
}

/**
 * Generate a valid Touchstone .s2p or .s4p string from an ABCD generator function
 */
export function exportTouchstoneString(freqsHz, s2pArray, opts = {}) {
  const { title = 'Generated by HFSS-3D SI Studio', z0 = 50, ports = 2 } = opts;
  const lines = [
    `! ${title}`,
    `! Date: ${new Date().toISOString()}`,
    `! Format: Frequency(GHz) S-Parameters (dB / Angle deg)`,
    `# GHZ S DB R ${ports === 4 ? z0 / 2 : z0}`,
  ];
  const fmt = (c) => {
    const db = toDB(cAbs(c));
    const deg = (cArg(c) * 180) / Math.PI;
    return `${db.toFixed(4)} ${deg.toFixed(3)}`;
  };
  for (let i = 0; i < freqsHz.length; i++) {
    const fGhz = (freqsHz[i] / 1e9).toFixed(6);
    const { s11, s12, s21, s22 } = s2pArray[i];
    if (ports === 2) {
      lines.push(`${fGhz} ${fmt(s11)} ${fmt(s21)} ${fmt(s12)} ${fmt(s22)}`);
    } else if (ports === 4) {
      // Construct symmetric differential 4-port (P1,P3 -> P2,P4) where S_DD matches s2pArray and S_CC has slight coupling
      const scc11 = cScale(s11, 0.7);
      const scc21 = cScale(s21, 0.85);
      const half = (a, b) => cScale(cAdd(a, b), 0.5);
      const halfDiff = (a, b) => cScale(cSub(a, b), 0.5);
      const a11 = half(s11, scc11), a13 = halfDiff(scc11, s11);
      const a21 = half(s21, scc21), a23 = halfDiff(scc21, s21);
      const a12 = half(s12, scc21), a14 = halfDiff(scc21, s12);
      const a22 = half(s22, scc11), a24 = halfDiff(scc11, s22);
      lines.push(`${fGhz} ${fmt(a11)} ${fmt(a12)} ${fmt(a13)} ${fmt(a14)}`);
      lines.push(`        ${fmt(a21)} ${fmt(a22)} ${fmt(a23)} ${fmt(a24)}`);
      lines.push(`        ${fmt(a13)} ${fmt(a14)} ${fmt(a11)} ${fmt(a12)}`);
      lines.push(`        ${fmt(a23)} ${fmt(a24)} ${fmt(a21)} ${fmt(a22)}`);
    }
  }
  return lines.join('\n') + '\n';
}

// ---------------- Radix-2 FFT / IFFT ----------------
export function fftRadix2(re, im, inverse = false) {
  const n = re.length;
  // Bit reversal permutation
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let tmp = re[i]; re[i] = re[j]; re[j] = tmp;
      tmp = im[i]; im[i] = im[j]; im[j] = tmp;
    }
  }
  const sign = inverse ? 1 : -1;
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (sign * 2 * Math.PI) / len;
    const wLenRe = Math.cos(ang);
    const wLenIm = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let wRe = 1, wIm = 0;
      const half = len >> 1;
      for (let j = 0; j < half; j++) {
        const uRe = re[i + j], uIm = im[i + j];
        const vRe = re[i + j + half] * wRe - im[i + j + half] * wIm;
        const vIm = re[i + j + half] * wIm + im[i + j + half] * wRe;
        re[i + j] = uRe + vRe;
        im[i + j] = uIm + vIm;
        re[i + j + half] = uRe - vRe;
        im[i + j + half] = uIm - vIm;
        const nextWRe = wRe * wLenRe - wIm * wLenIm;
        wIm = wRe * wLenIm + wIm * wLenRe;
        wRe = nextWRe;
      }
    }
  }
  if (inverse) {
    for (let i = 0; i < n; i++) {
      re[i] /= n;
      im[i] /= n;
    }
  }
}

// ---------------- Channel Cascade + Impulse Response + TX FFE ----------------

/**
 * Compute full frequency-domain cascaded channel S-parameters
 * blocks: array of { id, name, type, enabled, mode: 'parametric'|'touchstone', params, touchstone }
 */
export function estimateTouchstoneDelaySec(ts) {
  if (!ts || !ts.freqsHz || ts.freqsHz.length < 3) return 0;
  if (typeof ts._estDelaySec === 'number') return ts._estDelaySec;
  const { freqsHz, s2p } = ts;
  const samples = [];
  for (let i = 1; i < freqsHz.length; i++) {
    const f = freqsHz[i];
    if (f < 0.2e9 || f > 5e9) continue;
    const df = freqsHz[i] - freqsHz[i - 1];
    if (df <= 0) continue;
    let dp = cArg(s2p[i].s21) - cArg(s2p[i - 1].s21);
    if (dp > Math.PI) dp -= 2 * Math.PI;
    else if (dp < -Math.PI) dp += 2 * Math.PI;
    const td = -dp / (2 * Math.PI * df);
    if (td > 0 && td < 60e-9) samples.push(td);
  }
  samples.sort((a, b) => a - b);
  const est = samples.length ? samples[samples.length >> 1] : 0;
  ts._estDelaySec = est;
  return est;
}

export function simulateChannelFrequency(blocks, opts = {}) {
  const {
    nFreq: reqNFreq = 512,     // minimum bins from 0 to fMax (inclusive -> nFreq+1 points)
    fMaxGHz = 64,
    z0 = 50,
  } = opts;

  const fMax = fMaxGHz * 1e9;
  let estDelaySec = 0;
  for (const b of blocks) {
    if (!b.enabled) continue;
    if (b.mode === 'touchstone' && b.touchstone) {
      estDelaySec += estimateTouchstoneDelaySec(b.touchstone);
    } else if (b.type === 'trace') {
      estDelaySec += ((b.params.lengthMm || 0) * 1e-3 * Math.sqrt(b.params.er || 3.6)) / 2.99792458e8;
    }
  }
  // Ensure IFFT window 1/df >= max(8ns, 3.0 * estDelaySec + 4ns) so 2m DACs (~14ns) never wrap around
  const minWinSec = Math.max(8e-9, estDelaySec * 3.0 + 4e-9);
  let nFreq = reqNFreq;
  while (nFreq < 4096 && (nFreq / fMax) < minWinSec) {
    nFreq *= 2;
  }

  const df = fMax / nFreq;
  const freqsHz = new Float64Array(nFreq + 1);
  const sTotal = new Array(nFreq + 1);
  const blockS = {};

  for (const b of blocks) {
    blockS[b.id] = new Array(nFreq + 1);
  }

  for (let i = 0; i <= nFreq; i++) {
    const f = i * df;
    freqsHz[i] = f;
    let Mtotal = abcdIdentity();

    for (const b of blocks) {
      if (!b.enabled) continue;
      let Mb;
      if (b.mode === 'touchstone' && b.touchstone) {
        const sVal = evalTouchstoneAt(b.touchstone, f);
        blockS[b.id][i] = sVal;
        Mb = sToAbcd(sVal, b.touchstone.seZ0 || z0);
      } else {
        if (b.type === 'pad') Mb = computePadABCD(f, b.params);
        else if (b.type === 'via') Mb = computeViaABCD(f, b.params);
        else if (b.type === 'clearance') Mb = computeClearanceABCD(f, b.params);
        else if (b.type === 'connector') Mb = computeConnectorABCD(f, b.params);
        else Mb = computeTraceABCD(f, b.params, z0);
        blockS[b.id][i] = abcdToS(Mb, z0);
      }
      Mtotal = mat2Mul(Mtotal, Mb);
    }

    sTotal[i] = abcdToS(Mtotal, z0);
  }

  return { freqsHz, df, fMax, nFreq, z0, sTotal, blockS };
}

/**
 * Compute Channel Impulse Response h(t), Step Response, TDR Z(t),
 * Single-Bit Pulse Response p(t), and TX FFE Equalized responses.
 *
 * TX FFE supports:
 * - up to 4 pre-cursors: taps.pre = [c(-4), c(-3), c(-2), c(-1)] (or indexed by lag -4..-1)
 * - main cursor: taps.main = c(0)
 * - up to 6 post-cursors: taps.post = [c(+1), c(+2), c(+3), c(+4), c(+5), c(+6)]
 */
export function computeTimeDomainAndFFE(freqSim, txConfig) {
  const { freqsHz, df, fMax, nFreq, z0, sTotal } = freqSim;
  const {
    dataRateGbps = 56,          // Gbps (for PAM4: baud = dataRate/2; for NRZ: baud = dataRate)
    modulation = 'PAM4',        // 'NRZ' | 'PAM4'
    riseTimePs = 10,
    txSwingMv = 800,            // peak-to-peak differential swing mV
    windowType = 'tukey',       // 'tukey' | 'raised_cosine' | 'none'
    preCursors = [0, 0, -0.02, -0.10],                // [c-4, c-3, c-2, c-1]
    mainCursor = 0.72,                                // c0
    postCursors = [-0.12, 0.04, 0, 0, 0, 0],          // [c+1 .. c+6]
    preCount = 4,               // 0..4 active pre-cursors
    postCount = 6,              // 0..6 active post-cursors
    normalizeTaps = true,
  } = txConfig;

  const baudGHz = modulation === 'PAM4' ? dataRateGbps * 0.5 : dataRateGbps;
  const uiSec = 1 / (baudGHz * 1e9);
  const uiPs = uiSec * 1e12;
  const nyquistHz = (baudGHz * 0.5) * 1e9;

  // Build full tap map: lag -> weight (-4..+nPost, supporting up to 40 post-cursors)
  const nPreActive = Math.max(0, Math.min(4, preCount));
  const nPostActive = Math.max(0, Math.min(40, postCount));
  const maxPostDisplay = Math.max(6, nPostActive);
  const rawTaps = [];
  for (let k = -4; k <= maxPostDisplay; k++) {
    let w = 0;
    if (k < 0) {
      const idx = 4 + k; // -4->0, -3->1, -2->2, -1->3
      const active = Math.abs(k) <= nPreActive;
      w = active ? (preCursors[idx] || 0) : 0;
    } else if (k === 0) {
      w = mainCursor;
    } else {
      const idx = k - 1; // +1->0 .. +40->39
      const active = k <= nPostActive;
      w = active ? (postCursors[idx] || 0) : 0;
    }
    rawTaps.push({ k, w });
  }

  let l1Norm = rawTaps.reduce((acc, t) => acc + Math.abs(t.w), 0);
  if (l1Norm < 1e-6) l1Norm = 1;
  const taps = rawTaps.map((t) => ({
    k: t.k,
    w: normalizeTaps ? t.w / l1Norm : t.w,
  }));

  // 4x oversampled Radix-2 IFFT for smooth high-resolution impulse response
  const padFactor = 4;
  const nFFT = 2 * nFreq * padFactor; // e.g. 2 * 512 * 4 = 4096
  const fs = nFFT * df;               // effective sample rate
  const dt = 1 / fs;                  // time step (s)
  const dtPs = dt * 1e12;

  // Frequency window to suppress brick-wall truncation Gibbs ringing
  const win = new Float64Array(nFreq + 1);
  for (let i = 0; i <= nFreq; i++) {
    const u = i / nFreq;
    if (windowType === 'none') {
      win[i] = 1;
    } else if (windowType === 'raised_cosine') {
      win[i] = 0.5 * (1 + Math.cos(Math.PI * u));
    } else {
      // Tukey cosine taper on top 25% of bandwidth
      win[i] = u <= 0.75 ? 1 : 0.5 * (1 + Math.cos(Math.PI * ((u - 0.75) / 0.25)));
    }
  }

  // Helper: Hermitian symmetric IFFT of a frequency array H[0..nFreq]
  // Returns continuous-time impulse response scaled so sum(h[n]) = H(0) (discrete) and h_cont = h_disc / dt
  const doHermitianIFFT = (Harr) => {
    const re = new Float64Array(nFFT);
    const im = new Float64Array(nFFT);
    re[0] = Harr[0].re * win[0];
    im[0] = 0;
    for (let i = 1; i < nFreq; i++) {
      const hr = Harr[i].re * win[i];
      const hi = Harr[i].im * win[i];
      re[i] = hr;
      im[i] = hi;
      re[nFFT - i] = hr;
      im[nFFT - i] = -hi;
    }
    re[nFreq] = Harr[nFreq].re * win[nFreq];
    im[nFreq] = 0;
    fftRadix2(re, im, true);
    // Multiply by padFactor so sum(re) equals DC gain H(0)
    for (let i = 0; i < nFFT; i++) re[i] *= padFactor;
    return re;
  };

  // 1. Raw Channel Impulse Response h_raw[n] (discrete sample weights, sum = S21(0))
  const s21Arr = sTotal.map((s) => s.s21);
  const hRawDisc = doHermitianIFFT(s21Arr);

  // 2. TX FFE Frequency Response & Equalized S21_eq(f)
  const hFFE = new Array(nFreq + 1);
  const s21EqArr = new Array(nFreq + 1);
  for (let i = 0; i <= nFreq; i++) {
    const f = freqsHz[i];
    let sumRe = 0, sumIm = 0;
    for (const { k, w } of taps) {
      if (w === 0) continue;
      // H_ffe(f) = sum c_k * exp(-j 2 pi f k UI)
      const phi = -2 * Math.PI * f * k * uiSec;
      sumRe += w * Math.cos(phi);
      sumIm += w * Math.sin(phi);
    }
    hFFE[i] = C(sumRe, sumIm);
    s21EqArr[i] = cMul(s21Arr[i], hFFE[i]);
  }
  const hEqDisc = doHermitianIFFT(s21EqArr);

  // 3. Single-Bit Pulse Response (Raw & Equalized) using Gaussian-filtered rectangular pulse
  const sigmaT = Math.max(dt, (riseTimePs * 1e-12) / 2.56);
  const sbrRawArr = new Array(nFreq + 1);
  const sbrEqArr = new Array(nFreq + 1);
  for (let i = 0; i <= nFreq; i++) {
    const f = freqsHz[i];
    // Sinc of UI pulse * Gaussian edge filter
    const x = Math.PI * f * uiSec;
    const sinc = x < 1e-9 ? 1 : Math.sin(x) / x;
    const gauss = Math.exp(-0.5 * Math.pow(2 * Math.PI * f * sigmaT, 2));
    // Shift by +0.5 UI so pulse starts at t=0 rather than -0.5 UI
    const shift = C(Math.cos(-x), Math.sin(-x));
    const Ptx = cScale(shift, sinc * gauss);
    sbrRawArr[i] = cMul(s21Arr[i], Ptx);
    sbrEqArr[i] = cMul(s21EqArr[i], Ptx);
  }
  const pulseScale = uiSec / (dt * padFactor);
  const pRaw = doHermitianIFFT(sbrRawArr);
  const pEq = doHermitianIFFT(sbrEqArr);
  for (let i = 0; i < nFFT; i++) {
    pRaw[i] *= pulseScale;
    pEq[i] *= pulseScale;
  }

  // Continuous-time impulse response in units of 1/ns (so integral h(t) dt_ns = S21(0)):
  const hScalePerNs = 1e-9 / (dt * padFactor);
  const hRawPerNs = new Float64Array(nFFT);
  const hEqPerNs = new Float64Array(nFFT);
  for (let i = 0; i < nFFT; i++) {
    hRawPerNs[i] = hRawDisc[i] * hScalePerNs;
    hEqPerNs[i] = hEqDisc[i] * hScalePerNs;
  }

  // 4. Step Response & TDR Impedance Profile Z(t) from S11(f)
  const s11Arr = sTotal.map((s) => s.s11);
  // Apply Gaussian low-pass to S11 for physical TDR edge rise time
  const tdrRiseSec = Math.max(12e-12, riseTimePs * 1e-12);
  const tdrSigma = tdrRiseSec / 2.56;
  const s11Filt = s11Arr.map((val, i) => {
    const f = freqsHz[i];
    const g = Math.exp(-0.5 * Math.pow(2 * Math.PI * f * tdrSigma, 2));
    return cScale(val, g);
  });
  const s11Imp = doHermitianIFFT(s11Filt);
  const tdrRho = new Float64Array(nFFT);
  const tdrZ = new Float64Array(nFFT);
  const preWin = Math.min(Math.floor(nFFT * 0.05), Math.ceil((4 * tdrSigma) / dt));
  let accRho = 0;
  for (let i = nFFT - preWin; i < nFFT; i++) {
    accRho += s11Imp[i] / padFactor;
  }
  for (let i = 0; i < nFFT; i++) {
    // Discrete integral of reflection impulse response gives step reflection rho(t)
    accRho += s11Imp[i] / padFactor;
    const rhoClamped = Math.max(-0.92, Math.min(0.92, accRho));
    tdrRho[i] = rhoClamped;
    tdrZ[i] = z0 * ((1 + rhoClamped) / (1 - rhoClamped));
  }

  // 5. Find main peak of Raw & Equalized Pulse Response and extract cursor samples (-4 .. +maxPostDisplay UI)
  // Restrict search to causal half [0, nFFT * 0.65]
  const maxSearchIdx = Math.floor(nFFT * 0.65);
  let peakRawIdx = 0, peakRawVal = -1;
  for (let i = 0; i < maxSearchIdx; i++) {
    if (pRaw[i] > peakRawVal) { peakRawVal = pRaw[i]; peakRawIdx = i; }
  }
  let peakEqIdx = 0, peakEqVal = -1;
  for (let i = 0; i < maxSearchIdx; i++) {
    if (pEq[i] > peakEqVal) { peakEqVal = pEq[i]; peakEqIdx = i; }
  }

  const sampleLinear = (arr, idxFloat) => {
    const i0 = Math.floor(idxFloat);
    if (i0 < 0 || i0 >= arr.length - 1) return 0;
    const frac = idxFloat - i0;
    return arr[i0] * (1 - frac) + arr[i0 + 1] * frac;
  };

  const samplesPerUI = uiSec / dt;
  const cursorSamplesRaw = [];
  const cursorSamplesEq = [];
  for (let k = -4; k <= maxPostDisplay; k++) {
    const idxR = peakRawIdx + k * samplesPerUI;
    const idxE = peakEqIdx + k * samplesPerUI;
    cursorSamplesRaw.push({ k, tPs: idxR * dtPs, val: sampleLinear(pRaw, idxR) });
    cursorSamplesEq.push({ k, tPs: idxE * dtPs, val: sampleLinear(pEq, idxE) });
  }

  // Compute Peak Distortion Analysis (PDA) Worst-Case Eye Height & ISI metrics (covers up to 40+ post-cursors)
  const pdaPostMax = Math.max(48, nPostActive + 12);
  const computePDA = (pArr, pPeakIdx) => {
    const main = pArr[pPeakIdx];
    let preISI = 0, postISI = 0;
    for (let k = -12; k <= pdaPostMax; k++) {
      if (k === 0) continue;
      const v = Math.abs(sampleLinear(pArr, pPeakIdx + k * samplesPerUI));
      if (k < 0) preISI += v;
      else postISI += v;
    }
    const totalISI = preISI + postISI;
    // For NRZ: levels {-1, +1} -> eye opening = main - totalISI (scaled by txSwingMv/2 -> full eye = txSwingMv * (main - totalISI))
    // For PAM4: levels {-1, -1/3, +1/3, +1} -> step = 2/3, inner eye opening = (main/3 - totalISI) * txSwingMv
    const halfSwing = txSwingMv * 0.5;
    const eyeHeightMv = modulation === 'PAM4'
      ? Math.max(0, (main / 3 - totalISI) * txSwingMv)
      : Math.max(0, (main - totalISI) * txSwingMv);

    // Estimate eye width by scanning phase offsets across [-0.5 UI, +0.5 UI]
    const nPhase = 40;
    let openPhases = 0;
    for (let s = 0; s < nPhase; s++) {
      const offsetUI = -0.5 + (s + 0.5) / nPhase;
      const center = pPeakIdx + offsetUI * samplesPerUI;
      const mVal = sampleLinear(pArr, center);
      let isi = 0;
      for (let k = -10; k <= pdaPostMax; k++) {
        if (k === 0) continue;
        isi += Math.abs(sampleLinear(pArr, center + k * samplesPerUI));
      }
      const open = modulation === 'PAM4' ? (mVal / 3 - isi) : (mVal - isi);
      if (open > 0) openPhases++;
    }
    const eyeWidthUI = openPhases / nPhase;
    const snrDb = 20 * Math.log10(Math.max(1e-6, main) / Math.max(1e-6, totalISI));
    return {
      main,
      mainMv: main * halfSwing,
      preISI,
      postISI,
      totalISI,
      eyeHeightMv,
      eyeWidthUI,
      eyeWidthPs: eyeWidthUI * uiPs,
      snrDb,
    };
  };

  const pdaRaw = computePDA(pRaw, peakRawIdx);
  const pdaEq = computePDA(pEq, peakEqIdx);

  // Insertion Loss & Return Loss at Nyquist
  const nyqIdx = Math.min(nFreq, Math.round(nyquistHz / df));
  const ilNyquistDb = toDB(cAbs(sTotal[nyqIdx].s21));
  const rlNyquistDb = toDB(cAbs(sTotal[nyqIdx].s11));
  const ilEqNyquistDb = toDB(cAbs(s21EqArr[nyqIdx]));

  // Impulse response peak time & amplitude
  let hPeakIdx = 0, hPeakVal = -1;
  for (let i = 0; i < maxSearchIdx; i++) {
    if (Math.abs(hRawPerNs[i]) > hPeakVal) {
      hPeakVal = Math.abs(hRawPerNs[i]);
      hPeakIdx = i;
    }
  }

  return {
    nFFT,
    dt,
    dtPs,
    uiSec,
    uiPs,
    baudGHz,
    nyquistGHz: nyquistHz / 1e9,
    taps,
    hFFE,
    s21EqArr,
    hRawPerNs,
    hEqPerNs,
    pRaw,
    pEq,
    tdrZ,
    tdrRho,
    hPeakIdx,
    hPeakTimePs: hPeakIdx * dtPs,
    peakRawIdx,
    peakRawTimePs: peakRawIdx * dtPs,
    peakEqIdx,
    peakEqTimePs: peakEqIdx * dtPs,
    samplesPerUI,
    cursorSamplesRaw,
    cursorSamplesEq,
    pdaRaw,
    pdaEq,
    ilNyquistDb,
    rlNyquistDb,
    ilEqNyquistDb,
  };
}

/**
 * Auto-Optimize TX FFE Taps (MMSE / Regularized Zero-Forcing)
 * Supports preCount in [0..4] and postCount in [0..40]
 */
export function optimizeTXFFE(pRaw, peakRawIdx, samplesPerUI, preCount = 4, postCount = 6, lambda = 1e-4) {
  const nPre = Math.max(0, Math.min(4, preCount));
  const nPost = Math.max(0, Math.min(40, postCount));
  const nTaps = nPre + 1 + nPost;

  const sampleLin = (idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= pRaw.length - 1) return 0;
    const f = idxF - i0;
    return pRaw[i0] * (1 - f) + pRaw[i0 + 1] * f;
  };

  // Sample pulse response over window m in [-8 .. +max(18, nPost + 16)]
  const mMin = -8, mMax = Math.max(18, nPost + 16);
  const nRows = mMax - mMin + 1;
  const P = Array.from({ length: nRows }, () => new Float64Array(nTaps));
  const target = new Float64Array(nRows);

  for (let r = 0; r < nRows; r++) {
    const m = mMin + r;
    target[r] = m === 0 ? 1.0 : 0.0;
    for (let j = 0; j < nTaps; j++) {
      const k = -nPre + j; // tap lag
      P[r][j] = sampleLin(peakRawIdx + (m - k) * samplesPerUI);
    }
  }

  // Normal equations: (P^T P + lambda * I) c = P^T target
  const A = Array.from({ length: nTaps }, () => new Float64Array(nTaps));
  const b = new Float64Array(nTaps);
  for (let i = 0; i < nTaps; i++) {
    for (let j = 0; j < nTaps; j++) {
      let s = 0;
      for (let r = 0; r < nRows; r++) s += P[r][i] * P[r][j];
      A[i][j] = s + (i === j ? lambda : 0);
    }
    let sb = 0;
    for (let r = 0; r < nRows; r++) sb += P[r][i] * target[r];
    b[i] = sb;
  }

  // Gaussian elimination with partial pivoting
  const x = solveLinearSystem(A, b);

  // Normalize L1 norm = 1 (TX swing constraint) and ensure main cursor > 0
  let l1 = 0;
  for (let i = 0; i < nTaps; i++) l1 += Math.abs(x[i]);
  if (l1 < 1e-9) l1 = 1;
  const sign = x[nPre] < 0 ? -1 : 1;

  const preCursors = [0, 0, 0, 0];
  let mainCursor = 1;
  const postCursors = new Array(40).fill(0);

  for (let j = 0; j < nTaps; j++) {
    const k = -nPre + j;
    const val = Number(((sign * x[j]) / l1).toFixed(4));
    if (k < 0) preCursors[4 + k] = val;
    else if (k === 0) mainCursor = val;
    else postCursors[k - 1] = val;
  }

  return { preCursors, mainCursor, postCursors };
}

function solveLinearSystem(A, b) {
  const n = b.length;
  const M = A.map((row, i) => {
    const r = new Float64Array(n + 1);
    r.set(row);
    r[n] = b[i];
    return r;
  });

  for (let col = 0; col < n; col++) {
    let pivot = col;
    for (let r = col + 1; r < n; r++) {
      if (Math.abs(M[r][col]) > Math.abs(M[pivot][col])) pivot = r;
    }
    if (pivot !== col) {
      const tmp = M[col]; M[col] = M[pivot]; M[pivot] = tmp;
    }
    const diag = Math.abs(M[col][col]) < 1e-12 ? 1e-12 : M[col][col];
    for (let r = col + 1; r < n; r++) {
      const factor = M[r][col] / diag;
      for (let c = col; c <= n; c++) M[r][c] -= factor * M[col][c];
    }
  }

  const x = new Float64Array(n);
  for (let r = n - 1; r >= 0; r--) {
    let sum = M[r][n];
    for (let c = r + 1; c < n; c++) sum -= M[r][c] * x[c];
    x[r] = sum / (Math.abs(M[r][r]) < 1e-12 ? 1e-12 : M[r][r]);
  }
  return x;
}

/**
 * Generate PRBS eye traces from pulse response p(t)
 */
export function generateEyeTraces(pArr, peakIdx, samplesPerUI, modulation = 'PAM4', txSwingMv = 800, numUI = 140) {
  const ptsPer2UI = 80; // 2 UI wide eye diagram
  const traces = [];
  const halfSwing = txSwingMv * 0.5;

  // Deterministic PRBS-like symbol stream (sized to cover up to +44 UI post-cursor tails)
  const symbols = new Float64Array(numUI + 96);
  let lfsr = 0x5A3F1;
  const nextBit = () => {
    const bit = ((lfsr >> 0) ^ (lfsr >> 2) ^ (lfsr >> 3) ^ (lfsr >> 5)) & 1;
    lfsr = (lfsr >> 1) | (bit << 18);
    return bit;
  };
  for (let i = 0; i < symbols.length; i++) {
    if (modulation === 'PAM4') {
      const b1 = nextBit(), b0 = nextBit();
      const lvl = (b1 << 1) | b0;
      symbols[i] = lvl === 0 ? -1 : lvl === 1 ? -1 / 3 : lvl === 2 ? 1 / 3 : 1;
    } else {
      symbols[i] = nextBit() ? 1 : -1;
    }
  }

  const sampleLin = (idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= pArr.length - 1) return 0;
    const f = idxF - i0;
    return pArr[i0] * (1 - f) + pArr[i0 + 1] * f;
  };

  // Precompute sampled pulse kernel for offsets k = -8..+44 across each phase step in 2 UI
  const kMin = -8, kMax = 44;
  const kLen = kMax - kMin + 1;
  const kernel = Array.from({ length: ptsPer2UI }, (_, s) => {
    const phaseUI = -1.0 + (2.0 * s) / (ptsPer2UI - 1); // -1 UI to +1 UI
    const row = new Float64Array(kLen);
    for (let ki = 0; ki < kLen; ki++) {
      const k = kMin + ki;
      row[ki] = sampleLin(peakIdx + (phaseUI - k) * samplesPerUI);
    }
    return row;
  });

  for (let sym = 16; sym < 16 + numUI; sym += 2) {
    const trace = new Float32Array(ptsPer2UI);
    for (let s = 0; s < ptsPer2UI; s++) {
      const kRow = kernel[s];
      let v = 0;
      for (let ki = 0; ki < kLen; ki++) {
        v += symbols[sym + kMin + ki] * kRow[ki];
      }
      trace[s] = v * halfSwing;
    }
    traces.push(trace);
  }
  return { traces, ptsPer2UI };
}

// =========================================================================
// IEEE 802.3dj RECEIVER EQUALIZATION ENGINE (CTLE + AUTO RX FFE + DFE)
// =========================================================================

export const IEEE8023DJ_RX_PRESETS = {
  kr_cr_200g: {
    name: 'IEEE 802.3dj KR/CR (200G/lane, 106.25 GBd)',
    ctleEnabled: true,
    ctleMode: '8023dj_std', // fz1=fb/2.5, fp1=fb/2.5, fp2=fb, fz2=fp3=fb/80
    g1Db: -10,
    g2Db: -3,
    frRatio: 0.556,         // 4th-order Bessel-Thomson reference filter fr = 0.556 * fb
    ffePreTaps: 5,          // d_w = 5 pre-cursors (802.3dj Table 176D/176E)
    ffePostTaps: 9,         // N_fix = 14 -> 5 pre + main + 9 post = 15 fixed taps
    floatBanks: 2,          // N_g = 2 floating banks of N_f = 4 taps up to N_max = 50 UI
    floatTapsPerBank: 4,
    floatMaxUI: 50,
    wMax: 1.5,
    dfeEnabled: true,
    dfeTaps: 1,             // IEEE 802.3dj 1-tap DFE
    dfeBMax: 0.50,
    dfeAuto: true,
    dfeManualB: [0.25, 0, 0, 0, 0, 0, 0, 0],
    noisePsdMvRms: 3.2,     // Receiver front-end + ADC effective RMS noise floor (mV)
    adcEnob: 6.5,           // ADC effective number of bits (quantization noise per 802.3dj)
  },
  c2m_tdecq: {
    name: 'IEEE 802.3dj C2M / TDECQ (15-Tap Auto FFE + 1-Tap DFE)',
    ctleEnabled: true,
    ctleMode: '8023dj_alt', // fz1=fb/4.233, fp1=fb/1.8973, fp2=fb/2.6562, fz2=fp3=fb/80
    g1Db: -8,
    g2Db: -2,
    frRatio: 0.556,
    ffePreTaps: 4,
    ffePostTaps: 10,        // 15-tap FFE total
    floatBanks: 0,
    floatTapsPerBank: 4,
    floatMaxUI: 50,
    wMax: 1.2,
    dfeEnabled: true,
    dfeTaps: 1,
    dfeBMax: 0.30,          // IEEE 802.3dj D2.0 C2M / TDECQ 1-tap DFE limit = 0.30
    dfeAuto: true,
    dfeManualB: [0.20, 0, 0, 0, 0, 0, 0, 0],
    noisePsdMvRms: 3.0,
    adcEnob: 6.8,
  },
  heavy_dsp: {
    name: 'IEEE 802.3dj Heavy DSP (24-Tap Auto FFE + 4-Tap DFE)',
    ctleEnabled: true,
    ctleMode: '8023dj_std',
    g1Db: -12,
    g2Db: -4,
    frRatio: 0.58,
    ffePreTaps: 6,
    ffePostTaps: 17,        // 24 fixed taps
    floatBanks: 2,
    floatTapsPerBank: 4,
    floatMaxUI: 50,
    wMax: 1.8,
    dfeEnabled: true,
    dfeTaps: 4,
    dfeBMax: 0.55,
    dfeAuto: true,
    dfeManualB: [0.30, 0.12, 0.06, 0.03, 0, 0, 0, 0],
    noisePsdMvRms: 3.2,
    adcEnob: 6.5,
  },
  long_reach_40post: {
    name: 'Extended Long-Reach DSP (40-Post Auto FFE + 1-Tap DFE)',
    ctleEnabled: true,
    ctleMode: '8023dj_std',
    g1Db: -10,
    g2Db: -3,
    frRatio: 0.556,
    ffePreTaps: 5,
    ffePostTaps: 40,        // 5 pre + main + 40 post = 46 fixed taps
    floatBanks: 0,
    floatTapsPerBank: 4,
    floatMaxUI: 60,
    wMax: 1.8,
    dfeEnabled: true,
    dfeTaps: 1,
    dfeBMax: 0.50,
    dfeAuto: true,
    dfeManualB: [0.25, 0, 0, 0, 0, 0, 0, 0],
    noisePsdMvRms: 2.1,
    adcEnob: 6.8,
  },
};

/**
 * Evaluate IEEE 802.3dj Reference Receiver Front-End Filter H_r(f) (4th-order Butterworth/Bessel-like)
 * and 2-Stage CTLE H_ctf(f) across the simulation frequency grid.
 */
export function computeRxCTLEAndFilter(freqsHz, baudHz, rxCfg) {
  const {
    ctleEnabled = true,
    ctleMode = '8023dj_std',
    g1Db = -10,
    g2Db = -3,
    frRatio = 0.556,
  } = rxCfg;

  const fb = Math.max(1e9, baudHz);
  const fr = Math.max(0.25, frRatio) * fb;

  // Official IEEE 802.3dj Table 178-13 / Annex 176A pole-zero ratios
  let fz1, fp1, fp2, fz2, fp3;
  if (ctleMode === '8023dj_alt') {
    fz1 = fb / 4.233;
    fp1 = fb / 1.8973;
    fp2 = fb / 2.6562;
    fz2 = fb / 80;
    fp3 = fb / 80;
  } else {
    // IEEE 802.3dj baseline Annex 176A
    fz1 = fb / 2.5;
    fp1 = fb / 2.5;
    fp2 = fb;
    fz2 = fb / 80;
    fp3 = fb / 80;
  }

  const g1Lin = Math.pow(10, g1Db / 20);
  const g2Lin = Math.pow(10, g2Db / 20);

  const n = freqsHz.length;
  const hRxFilter = new Array(n);
  const hCTLE = new Array(n);
  const hFrontEnd = new Array(n);

  // 4th-order Bessel-Thomson normalized polynomial coefficients (matched 3dB at f = fr):
  // B4(s) = 1 + 3.124 s + 4.391 s^2 + 3.201 s^3 + s^4 (where s = j * (f / fr) * 2.114 / 2.114 normalized to 3dB)
  // Using exact 3dB-normalized 4th-order Bessel-Thomson denominator:
  // s_n = j * 2.11391767 * (f / fr), D(s_n) = (s_n^4 + 10 s_n^3 + 45 s_n^2 + 105 s_n + 105) / 105
  const kBessel = 2.11391767;

  for (let i = 0; i < n; i++) {
    const f = freqsHz[i];
    const u = (f / fr) * kBessel;
    const u2 = u * u, u3 = u2 * u, u4 = u2 * u2;
    // D(j*u) = (105 - 45 u^2 + u^4) + j (105 u - 10 u^3)
    const denR = (105 - 45 * u2 + u4) / 105;
    const denI = (105 * u - 10 * u3) / 105;
    const hr = cDiv(C(1, 0), C(denR, denI));
    hRxFilter[i] = hr;

    let hc = C(1, 0);
    if (ctleEnabled) {
      // H_ctf(f) = (g1 + j f/fz1)(g2 + j f/fz2) / ((1 + j f/fp1)(1 + j f/fp2)(1 + j f/fp3))
      const num1 = C(g1Lin, f / fz1);
      const num2 = C(g2Lin, f / fz2);
      const d1 = C(1, f / fp1);
      const d2 = C(1, f / fp2);
      const d3 = C(1, f / fp3);
      hc = cDiv(cMul(num1, num2), cMul(cMul(d1, d2), d3));
    }
    hCTLE[i] = hc;
    hFrontEnd[i] = cMul(hr, hc);
  }

  return { hRxFilter, hCTLE, hFrontEnd, fz1, fp1, fp2, fz2, fp3, fr };
}

/**
 * Automatic IEEE 802.3dj Receiver DSP FFE + Joint DFE MMSE Solver.
 *
 * The receiver automatically computes the optimal RX FFE weights w (fixed pre/main/post +
 * optional floating reflection tap banks) using colored-noise Wiener-Hopf MMSE equations,
 * jointly accounting for the DFE post-cursor cancellation target b within IEEE 802.3dj b_max bounds.
 */
export function solveAutoRxFFEDFE(pIn, peakIdx, samplesPerUI, hFrontEnd, freqsHz, df, uiSec, modulation, txSwingMv, rxCfg) {
  const {
    ffePreTaps = 5,
    ffePostTaps = 9,
    floatBanks = 0,
    floatTapsPerBank = 4,
    floatMaxUI = 50,
    wMax = 1.5,
    dfeEnabled = true,
    dfeTaps = 1,
    dfeBMax = 0.50,
    dfeAuto = true,
    dfeManualB = [],
    noisePsdMvRms = 3.2,
    adcEnob = 6.5,
  } = rxCfg;

  const nPre = Math.max(0, Math.min(8, ffePreTaps));
  const nPost = Math.max(1, Math.min(40, ffePostTaps));
  const nDfe = dfeEnabled ? Math.max(0, Math.min(8, dfeTaps)) : 0;
  const effFloatMaxUI = Math.max(floatMaxUI, nPost + floatBanks * floatTapsPerBank + 8);

  const sampleLin = (arr, idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= arr.length - 1) return 0;
    const f = idxF - i0;
    return arr[i0] * (1 - f) + arr[i0 + 1] * f;
  };

  // Symbol power sigma_x^2 for normalized alphabet:
  // NRZ {-1, +1} => sigma_x^2 = 1.0
  // PAM4 {-1, -1/3, +1/3, +1} => sigma_x^2 = (1 + 1/9 + 1/9 + 1)/4 = 5/9
  const sigmaX2 = modulation === 'PAM4' ? 5 / 9 : 1.0;
  const halfSwing = txSwingMv * 0.5;

  // Front-end noise + ADC quantization noise variance (normalized to halfSwing = 1)
  // Thermal noise at input scaled through |H_frontEnd(f)|^2
  const nFreq = freqsHz.length - 1;
  const nyqHz = 0.5 / uiSec;
  let psdWhiteSum = 0;
  let psdColoredSum = 0;
  for (let i = 0; i <= nFreq; i++) {
    const w = (i === 0 || i === nFreq) ? 0.5 : 1.0;
    const mag2 = cAbs(hFrontEnd[i]) ** 2;
    psdColoredSum += w * mag2;
    if (freqsHz[i] <= nyqHz) psdWhiteSum += w;
  }
  const ctleNoiseGain2 = psdColoredSum / Math.max(1, psdWhiteSum);

  // IEEE 802.3dj dynamic-range-dependent ADC quantization noise (Healey / Shakiba model):
  // The ADC full-scale range must accommodate the full worst-case ISI peak envelope entering the ADC.
  // CTLE shrinks low-frequency ISI before the ADC, reducing PAPR and slashing quantization noise!
  let adcPeakEnvelope = 0;
  const adcEnvMax = Math.max(48, nPost + 12);
  for (let k = -12; k <= adcEnvMax; k++) {
    adcPeakEnvelope += Math.abs(sampleLin(pIn, peakIdx + k * samplesPerUI));
  }
  const adcFullScaleNorm = Math.max(0.08, 1.15 * adcPeakEnvelope);
  const sigmaAdcNorm = adcFullScaleNorm / (Math.sqrt(12) * Math.pow(2, Math.max(4, adcEnob)));
  const sigmaThermalNorm = (noisePsdMvRms / Math.max(50, halfSwing));
  const baseNoiseVar = sigmaThermalNorm * sigmaThermalNorm;
  const adcNoiseVar = sigmaAdcNorm * sigmaAdcNorm;

  // Colored noise autocorrelation R_nn[lag] at integer UI lags
  const maxLag = Math.max(effFloatMaxUI + 12, nPre + nPost + 12);
  const rNN = new Float64Array(maxLag + 1);
  for (let lag = 0; lag <= maxLag; lag++) {
    let acc = 0;
    for (let i = 0; i <= nFreq; i++) {
      const wt = (i === 0 || i === nFreq) ? 0.5 : 1.0;
      const mag2 = cAbs(hFrontEnd[i]) ** 2;
      acc += wt * mag2 * Math.cos(2 * Math.PI * freqsHz[i] * lag * uiSec);
    }
    const rColored = (acc / Math.max(1, psdWhiteSum)) * baseNoiseVar;
    rNN[lag] = rColored + (lag === 0 ? adcNoiseVar : 0);
  }

  // Helper: solve MMSE FFE given active tap lag list `tapLags` and DFE target `bVec`
  const mMin = -Math.max(14, nPre + 8);
  const mMax = Math.max(effFloatMaxUI + 8, nPost + 24);
  const nRows = mMax - mMin + 1;

  const runWienerSolve = (tapLags, bVec, freeDfeRows = false) => {
    const M = tapLags.length;
    const P = Array.from({ length: nRows }, () => new Float64Array(M));
    const target = new Float64Array(nRows);
    const rowActive = new Uint8Array(nRows);

    for (let r = 0; r < nRows; r++) {
      const m = mMin + r;
      const isDfeRow = nDfe > 0 && m >= 1 && m <= nDfe;
      rowActive[r] = (freeDfeRows && isDfeRow) ? 0 : 1;
      if (m === 0) target[r] = 1.0;
      else if (isDfeRow && !freeDfeRows) target[r] = bVec[m - 1] || 0;
      else target[r] = 0.0;

      for (let j = 0; j < M; j++) {
        P[r][j] = sampleLin(pIn, peakIdx + (m - tapLags[j]) * samplesPerUI);
      }
    }

    const A = Array.from({ length: M }, () => new Float64Array(M));
    const rhs = new Float64Array(M);
    for (let i = 0; i < M; i++) {
      for (let j = 0; j < M; j++) {
        let s = 0;
        for (let r = 0; r < nRows; r++) {
          if (rowActive[r]) s += P[r][i] * P[r][j];
        }
        const lagDiff = Math.abs(tapLags[i] - tapLags[j]);
        const noiseTerm = (lagDiff <= maxLag ? rNN[lagDiff] : 0) / sigmaX2;
        A[i][j] = s + noiseTerm + (i === j ? 1e-6 : 0);
      }
      let sb = 0;
      for (let r = 0; r < nRows; r++) {
        if (rowActive[r]) sb += P[r][i] * target[r];
      }
      rhs[i] = sb;
    }

    let w = solveLinearSystem(A, rhs);

    // Normalize gain so w preserves peak pulse scale cleanly (unit DC/main-cursor normalization relative to pIn peak)
    const pPeak = Math.max(1e-4, Math.abs(pIn[peakIdx]));
    // Compute resulting equalized pulse samples y[m]
    const y = new Float64Array(nRows);
    for (let r = 0; r < nRows; r++) {
      let s = 0;
      for (let j = 0; j < M; j++) s += P[r][j] * w[j];
      y[r] = s;
    }
    const yMain = y[-mMin];
    const mainTapIdx = tapLags.indexOf(0);
    const scaleGain = Math.abs(yMain) > 1e-6 ? (pPeak / yMain) : 1.0;
    for (let j = 0; j < M; j++) w[j] *= scaleGain;
    // Enforce IEEE 802.3dj coefficient limit wMax relative to main tap w(0)
    const w0 = mainTapIdx >= 0 && Math.abs(w[mainTapIdx]) > 1e-6 ? Math.abs(w[mainTapIdx]) : 1.0;
    for (let j = 0; j < M; j++) {
      if (j === mainTapIdx) continue;
      const lim = wMax * w0;
      if (w[j] > lim) w[j] = lim;
      if (w[j] < -lim) w[j] = -lim;
    }
    // Recompute y with final w
    for (let r = 0; r < nRows; r++) {
      let s = 0;
      for (let j = 0; j < M; j++) s += P[r][j] * w[j];
      y[r] = s;
    }
    return { w, y, w0 };
  };

  // Step 1: Build fixed tap lags [-nPre .. +nPost]
  const fixedLags = [];
  for (let k = -nPre; k <= nPost; k++) fixedLags.push(k);

  // Step 2: Optional IEEE 802.3dj Floating Reflection Tap Bank discovery
  const floatLags = [];
  const floatBankLocations = [];
  if (floatBanks > 0 && effFloatMaxUI > nPost + floatTapsPerBank) {
    const prelim = runWienerSolve(fixedLags, new Float64Array(nDfe), nDfe > 0 && dfeAuto);
    const used = new Set(fixedLags);
    for (let bank = 0; bank < floatBanks; bank++) {
      let bestStart = -1, bestEnergy = 0;
      for (let start = nPost + 1; start <= effFloatMaxUI - floatTapsPerBank + 1; start++) {
        let overlap = false, energy = 0;
        for (let t = 0; t < floatTapsPerBank; t++) {
          const lag = start + t;
          if (used.has(lag)) { overlap = true; break; }
          const rIdx = lag - mMin;
          if (rIdx >= 0 && rIdx < nRows) energy += prelim.y[rIdx] * prelim.y[rIdx];
        }
        if (!overlap && energy > bestEnergy) {
          bestEnergy = energy;
          bestStart = start;
        }
      }
      if (bestStart > 0) {
        floatBankLocations.push({ bank: bank + 1, startUI: bestStart, endUI: bestStart + floatTapsPerBank - 1, energy: bestEnergy });
        for (let t = 0; t < floatTapsPerBank; t++) {
          used.add(bestStart + t);
          floatLags.push(bestStart + t);
        }
      }
    }
  }

  const allLags = [...fixedLags, ...floatLags].sort((a, b) => a - b);

  // Step 3: Joint Auto-FFE + DFE Solve (projected within IEEE 802.3dj |b_k| <= dfeBMax)
  let bVec = new Float64Array(nDfe);
  let res;
  if (nDfe === 0) {
    res = runWienerSolve(allLags, bVec, false);
  } else if (!dfeAuto) {
    for (let k = 0; k < nDfe; k++) {
      bVec[k] = Math.max(-dfeBMax, Math.min(dfeBMax, dfeManualB[k] || 0));
    }
    res = runWienerSolve(allLags, bVec, false);
  } else {
    // Pass 1: Unconstrained joint MMSE-DFE (lets DFE absorb natural post-cursor without FFE noise penalty!)
    res = runWienerSolve(allLags, bVec, true);
    const y0 = Math.max(1e-6, res.y[-mMin]);
    let clipped = false;
    for (let k = 0; k < nDfe; k++) {
      const rawB = res.y[-mMin + 1 + k] / y0;
      const clB = Math.max(-dfeBMax, Math.min(dfeBMax, rawB));
      if (Math.abs(clB - rawB) > 1e-5) clipped = true;
      bVec[k] = clB;
    }
    // Pass 2: If any DFE tap hit IEEE 802.3dj b_max limit, re-solve FFE targeting the clamped bVec!
    if (clipped) {
      res = runWienerSolve(allLags, bVec, false);
      const y0b = Math.max(1e-6, res.y[-mMin]);
      for (let k = 0; k < nDfe; k++) {
        bVec[k] = Math.max(-dfeBMax, Math.min(dfeBMax, res.y[-mMin + 1 + k] / y0b));
      }
    }
  }

  const { w, y } = res;
  const mainTapIdx = allLags.indexOf(0);
  const wMain = mainTapIdx >= 0 && Math.abs(w[mainTapIdx]) > 1e-9 ? w[mainTapIdx] : 1.0;

  // Build tap objects with normalized display weights (w_k / w_0)
  const floatSet = new Set(floatLags);
  const ffeTaps = allLags.map((k, i) => ({
    k,
    w: w[i],
    wNorm: w[i] / wMain,
    isFloat: floatSet.has(k),
    isMain: k === 0,
  }));

  // Compute exact Noise Enhancement Factor (NEF) & Post-EQ Noise Variance
  // Noise variance after CTLE + RX FFE: var_eq = w^T R_nn w
  let noiseVarEq = 0;
  for (let i = 0; i < allLags.length; i++) {
    for (let j = 0; j < allLags.length; j++) {
      const lagDiff = Math.abs(allLags[i] - allLags[j]);
      noiseVarEq += w[i] * w[j] * (lagDiff <= maxLag ? rNN[lagDiff] : 0);
    }
  }
  const yMain = Math.max(1e-6, y[-mMin]);
  // Normalize noise relative to main cursor gain so NEF is gain-invariant!
  const pPeakIn = Math.max(1e-6, Math.abs(pIn[peakIdx]));
  const totalBaseVar = baseNoiseVar + adcNoiseVar;
  const effNoiseVarNormToSignal = noiseVarEq / (yMain * yMain);
  const refNoiseVarNormToSignal = totalBaseVar / (pPeakIn * pPeakIn);
  const nefDb = 10 * Math.log10(Math.max(1e-4, noiseVarEq / Math.max(1e-12, totalBaseVar * (wMain * wMain))));
  const postNoiseRmsMv = Math.sqrt(Math.max(0, noiseVarEq)) * halfSwing;

  // Compute residual ISI before DFE and after DFE
  let isiVarBeforeDfe = 0, isiPeakBeforeDfe = 0;
  let isiVarAfterDfe = 0, isiPeakAfterDfe = 0;
  const dfeTapsActual = Array.from(bVec);

  for (let r = 0; r < nRows; r++) {
    const m = mMin + r;
    if (m === 0) continue;
    const valBefore = y[r];
    isiVarBeforeDfe += sigmaX2 * valBefore * valBefore;
    isiPeakBeforeDfe += Math.abs(valBefore);

    let valAfter = valBefore;
    if (nDfe > 0 && m >= 1 && m <= nDfe) {
      valAfter = valBefore - dfeTapsActual[m - 1] * yMain;
    }
    isiVarAfterDfe += sigmaX2 * valAfter * valAfter;
    isiPeakAfterDfe += Math.abs(valAfter);
  }

  // Signal amplitude A_s for PAM4 (L=4 -> 1/3) or NRZ (L=2 -> 1)
  const levelDiv = modulation === 'PAM4' ? 3 : 1;
  const sigAmpNorm = yMain / levelDiv;
  const sigAmpMv = sigAmpNorm * halfSwing;

  // IEEE 802.3dj COM estimate at DER0 = 1e-4 (Q_4 = 3.719)
  // Plus small TX/RX jitter penalty (~0.015 UI RMS scaled by slope)
  const slopeEst = Math.abs(sampleLin(pIn, peakIdx + 0.15 * samplesPerUI) - sampleLin(pIn, peakIdx - 0.15 * samplesPerUI)) / 0.3;
  const jitterVar = 0.012 * 0.012 * slopeEst * slopeEst * sigmaX2;
  const totalNoiseVarPostDfe = noiseVarEq + isiVarAfterDfe + jitterVar;
  const totalNoiseVarPreDfe = noiseVarEq + isiVarBeforeDfe + jitterVar;

  const snrPreDfeDb = 10 * Math.log10(Math.max(1e-9, sigmaX2 * yMain * yMain) / Math.max(1e-12, totalNoiseVarPreDfe));
  const snrPostDfeDb = 10 * Math.log10(Math.max(1e-9, sigmaX2 * yMain * yMain) / Math.max(1e-12, totalNoiseVarPostDfe));

  // Statistical + Peak Noise Amplitude A_ni at DER0 = 1e-4 for COM = 20*log10(A_s / A_ni)
  const qDer = 3.719;
  const aNi = Math.sqrt(Math.pow(qDer * Math.sqrt(noiseVarEq + jitterVar), 2) + Math.pow(Math.min(isiPeakAfterDfe, qDer * Math.sqrt(isiVarAfterDfe)), 2));
  const comDb = 20 * Math.log10(Math.max(1e-6, sigAmpNorm) / Math.max(1e-6, aNi));

  // VEO (Vertical Eye Opening in mV) and VEC (Vertical Eye Closure in dB)
  const veoMv = Math.max(0, 2 * (sigAmpNorm - aNi) * halfSwing);
  const omaEyeMv = 2 * sigAmpMv;
  const vecDb = veoMv > 0.1 ? 20 * Math.log10(Math.max(1.0, omaEyeMv / veoMv)) : 30.0;

  return {
    ffeTaps,
    floatBankLocations,
    dfeTaps: dfeTapsActual,
    yMain,
    sigAmpMv,
    postNoiseRmsMv,
    nefDb,
    ctleNoiseGainDb: 10 * Math.log10(Math.max(1e-4, ctleNoiseGain2)),
    isiPeakBeforeDfe,
    isiPeakAfterDfe,
    snrPreDfeDb,
    snrPostDfeDb,
    comDb,
    veoMv,
    vecDb,
    wMain,
    effNoiseVarNormToSignal,
    refNoiseVarNormToSignal,
  };
}

/**
 * Run full IEEE 802.3dj Receiver Equalization pipeline on top of current Channel + TX FFE:
 *   (Channel * TX_FFE) -> H_r(f) * H_CTLE(f) -> Auto-Adapted RX FFE -> RX DFE
 */
export function computeRxEqualization8023dj(freqSim, tdTx, txCfg, rxCfg) {
  const { freqsHz, df, nFreq } = freqSim;
  const { nFFT, dt, dtPs, uiSec, uiPs, baudGHz, samplesPerUI, s21EqArr } = tdTx;
  const { modulation, riseTimePs, txSwingMv, windowType = 'tukey' } = txCfg;

  const baudHz = baudGHz * 1e9;
  const padFactor = nFFT / (2 * nFreq);

  // 1. Compute RX Reference Filter H_r(f) and 2-stage IEEE 802.3dj CTLE H_ctf(f)
  const ctleObj = computeRxCTLEAndFilter(freqsHz, baudHz, rxCfg);
  const { hRxFilter, hCTLE, hFrontEnd } = ctleObj;

  // Window for causal IFFT
  const win = new Float64Array(nFreq + 1);
  for (let i = 0; i <= nFreq; i++) {
    const u = i / nFreq;
    if (windowType === 'none') win[i] = 1;
    else if (windowType === 'raised_cosine') win[i] = 0.5 * (1 + Math.cos(Math.PI * u));
    else win[i] = u <= 0.75 ? 1 : 0.5 * (1 + Math.cos(Math.PI * ((u - 0.75) / 0.25)));
  }

  const doPulseIFFT = (Harr) => {
    const sigmaT = Math.max(dt, (riseTimePs * 1e-12) / 2.56);
    const re = new Float64Array(nFFT), im = new Float64Array(nFFT);
    for (let i = 0; i <= nFreq; i++) {
      const f = freqsHz[i];
      const x = Math.PI * f * uiSec;
      const sinc = x < 1e-9 ? 1 : Math.sin(x) / x;
      const gauss = Math.exp(-0.5 * Math.pow(2 * Math.PI * f * sigmaT, 2));
      const Ptx = cScale(C(Math.cos(-x), Math.sin(-x)), sinc * gauss * win[i]);
      const prod = cMul(Harr[i], Ptx);
      if (i === 0 || i === nFreq) {
        re[i] = prod.re; im[i] = 0;
      } else {
        re[i] = prod.re; im[i] = prod.im;
        re[nFFT - i] = prod.re; im[nFFT - i] = -prod.im;
      }
    }
    fftRadix2(re, im, true);
    const scale = uiSec / dt;
    for (let i = 0; i < nFFT; i++) re[i] *= scale;
    return re;
  };

  // 2. Post-CTLE frequency & pulse response
  const hPostCTLE = s21EqArr.map((s, i) => cMul(s, hFrontEnd[i]));
  const pAfterCTLE = doPulseIFFT(hPostCTLE);

  const maxSearch = Math.floor(nFFT * 0.65);
  let peakCtleIdx = 0, peakCtleVal = -1;
  for (let i = 0; i < maxSearch; i++) {
    if (pAfterCTLE[i] > peakCtleVal) { peakCtleVal = pAfterCTLE[i]; peakCtleIdx = i; }
  }

  // 3. Automatically solve RX FFE + Joint DFE per IEEE 802.3dj!
  const solved = solveAutoRxFFEDFE(
    pAfterCTLE, peakCtleIdx, samplesPerUI,
    hFrontEnd, freqsHz, df, uiSec, modulation, txSwingMv, rxCfg
  );

  // 4. Compute RX FFE Frequency Response H_rxffe(f) and Total Equalized Linear Transfer H_total(f)
  const hRxFFE = new Array(nFreq + 1);
  const hTotalLin = new Array(nFreq + 1);
  for (let i = 0; i <= nFreq; i++) {
    const f = freqsHz[i];
    let sr = 0, si = 0;
    for (const tap of solved.ffeTaps) {
      const phi = -2 * Math.PI * f * tap.k * uiSec;
      sr += tap.w * Math.cos(phi);
      si += tap.w * Math.sin(phi);
    }
    hRxFFE[i] = C(sr, si);
    hTotalLin[i] = cMul(hPostCTLE[i], hRxFFE[i]);
  }

  // 5. Time-domain pulse response after Auto RX FFE (pAfterFFE) and effective slicer pulse after DFE (pAfterDFE)
  const pAfterFFE = doPulseIFFT(hTotalLin);
  // Keep clock phase locked to the exact MMSE-solved sampling lattice (peakCtleIdx)
  // so 1-tap DFE post-cursor energy does not pull the sampling instant off-phase
  const peakFfeIdx = peakCtleIdx;

  // Build effective slicer pulse response after DFE cancellation (subtracting b_k * yMain around +k UI window)
  const pAfterDFE = new Float64Array(pAfterFFE);
  if (rxCfg.dfeEnabled && solved.dfeTaps.length > 0) {
    const yMainFfe = pAfterFFE[peakFfeIdx];
    for (let k = 1; k <= solved.dfeTaps.length; k++) {
      const bVal = solved.dfeTaps[k - 1] * yMainFfe;
      if (Math.abs(bVal) < 1e-7) continue;
      // Subtract DFE feedback over the 1-UI symbol hold window centered at peakFfeIdx + k*UI
      const startIdx = Math.max(0, Math.round(peakFfeIdx + (k - 0.5) * samplesPerUI));
      const endIdx = Math.min(nFFT - 1, Math.round(peakFfeIdx + (k + 0.5) * samplesPerUI));
      for (let idx = startIdx; idx <= endIdx; idx++) {
        pAfterDFE[idx] -= bVal;
      }
    }
  }

  // Stage-by-stage input & CTLE SNR metrics for architectural progression display
  const sampleLin = (arr, idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= arr.length - 1) return 0;
    const f = idxF - i0;
    return arr[i0] * (1 - f) + arr[i0 + 1] * f;
  };
  const sigmaX2 = modulation === 'PAM4' ? 5 / 9 : 1.0;
  const rxIsiPostMax = Math.max(48, (rxCfg.ffePostTaps || 9) + 12);
  const calcStageSnr = (pArr, pIdx) => {
    const main = pArr[pIdx];
    let isiVar = 0;
    for (let k = -12; k <= rxIsiPostMax; k++) {
      if (k === 0) continue;
      const v = sampleLin(pArr, pIdx + k * samplesPerUI);
      isiVar += sigmaX2 * v * v;
    }
    const noiseNorm = (rxCfg.noisePsdMvRms || 3.2) / Math.max(50, txSwingMv * 0.5);
    return 10 * Math.log10(Math.max(1e-9, sigmaX2 * main * main) / Math.max(1e-12, isiVar + noiseNorm * noiseNorm));
  };

  const snrInputDb = calcStageSnr(tdTx.pEq, tdTx.peakEqIdx);
  const snrAfterCtleDb = calcStageSnr(pAfterCTLE, peakCtleIdx);

  // CTLE Nyquist Boost readout
  const nyqIdx = Math.min(nFreq, Math.round((baudHz * 0.5) / df));
  const ctleDcDb = toDB(cAbs(hCTLE[0]));
  const ctleNyqDb = toDB(cAbs(hCTLE[nyqIdx]));
  const ctleBoostDb = ctleNyqDb - ctleDcDb;

  // Estimate Post-DFE Eye Width across phase offsets
  const nPhase = 36;
  let openPhases = 0;
  const levelDiv = modulation === 'PAM4' ? 3 : 1;
  const noisePeakNorm = 3.719 * (solved.postNoiseRmsMv / Math.max(50, txSwingMv * 0.5));
  for (let s = 0; s < nPhase; s++) {
    const offUI = -0.5 + (s + 0.5) / nPhase;
    const cIdx = peakFfeIdx + offUI * samplesPerUI;
    const mV = sampleLin(pAfterFFE, cIdx);
    let isi = 0;
    for (let k = -12; k <= rxIsiPostMax; k++) {
      if (k === 0) continue;
      let v = sampleLin(pAfterFFE, cIdx + k * samplesPerUI);
      if (rxCfg.dfeEnabled && k >= 1 && k <= solved.dfeTaps.length) {
        v -= solved.dfeTaps[k - 1] * pAfterFFE[peakFfeIdx];
      }
      isi += Math.abs(v);
    }
    if ((mV / levelDiv) - Math.hypot(noisePeakNorm, isi * 0.55) > 0) openPhases++;
  }
  const eyeWidthUI = openPhases / nPhase;

  // Cursor table samples (-5 .. +10 UI) across stages
  const cursorComparison = [];
  for (let k = -5; k <= 10; k++) {
    const vIn = sampleLin(tdTx.pEq, tdTx.peakEqIdx + k * samplesPerUI);
    const vCtle = sampleLin(pAfterCTLE, peakCtleIdx + k * samplesPerUI);
    const vFfe = sampleLin(pAfterFFE, peakFfeIdx + k * samplesPerUI);
    const vDfe = (rxCfg.dfeEnabled && k >= 1 && k <= solved.dfeTaps.length)
      ? (vFfe - solved.dfeTaps[k - 1] * pAfterFFE[peakFfeIdx])
      : vFfe;
    cursorComparison.push({ k, vIn, vCtle, vFfe, vDfe });
  }

  return {
    ctleObj,
    hRxFilter,
    hCTLE,
    hFrontEnd,
    hPostCTLE,
    hRxFFE,
    hTotalLin,
    pAfterCTLE,
    pAfterFFE,
    pAfterDFE,
    peakCtleIdx,
    peakFfeIdx,
    peakFfeTimePs: peakFfeIdx * dtPs,
    ctleDcDb,
    ctleNyqDb,
    ctleBoostDb,
    snrInputDb,
    snrAfterCtleDb,
    eyeWidthUI,
    cursorComparison,
    ...solved,
  };
}

/**
 * Sweep IEEE 802.3dj CTLE (g1 in [-20..0 dB], g2 in [-6..0 dB]) jointly with Automatic RX FFE + DFE
 * to find the global maximum COM operating point!
 */
export function optimizeRxCTLE8023dj(freqSim, tdTx, txCfg, rxCfg) {
  let bestCom = -999;
  let bestG1 = rxCfg.g1Db;
  let bestG2 = rxCfg.g2Db;
  const g1List = [0, -2, -4, -6, -8, -10, -12, -14, -16, -18, -20];
  const g2List = [0, -2, -4, -6];

  for (const g1 of g1List) {
    for (const g2 of g2List) {
      const cand = computeRxEqualization8023dj(freqSim, tdTx, txCfg, { ...rxCfg, ctleEnabled: true, g1Db: g1, g2Db: g2 });
      if (cand.comDb > bestCom) {
        bestCom = cand.comDb;
        bestG1 = g1;
        bestG2 = g2;
      }
    }
  }
  // Fine 1 dB refinement around best (g1, g2)
  for (let dg1 = -1; dg1 <= 1; dg1++) {
    for (let dg2 = -1; dg2 <= 1; dg2++) {
      const g1 = Math.max(-20, Math.min(0, bestG1 + dg1));
      const g2 = Math.max(-6, Math.min(0, bestG2 + dg2));
      const cand = computeRxEqualization8023dj(freqSim, tdTx, txCfg, { ...rxCfg, ctleEnabled: true, g1Db: g1, g2Db: g2 });
      if (cand.comDb > bestCom) {
        bestCom = cand.comDb;
        bestG1 = g1;
        bestG2 = g2;
      }
    }
  }
  return { g1Db: bestG1, g2Db: bestG2, comDb: bestCom };
}

/**
 * Generate Post-RX Eye Diagram traces with true symbol-by-symbol nonlinear DFE feedback subtraction
 * plus Gaussian receiver noise scaled by Post-EQ RMS noise!
 */
export function generateRxDFEEyeTraces(pAfterFFE, peakIdx, samplesPerUI, dfeTaps, dfeEnabled, modulation, txSwingMv, postNoiseRmsMv = 3.0, numUI = 140) {
  const ptsPer2UI = 84;
  const traces = [];
  const halfSwing = txSwingMv * 0.5;
  const symbols = new Float64Array(numUI + 96);
  let lfsr = 0x5A3F1;
  const nextBit = () => {
    const bit = ((lfsr >> 0) ^ (lfsr >> 2) ^ (lfsr >> 3) ^ (lfsr >> 5)) & 1;
    lfsr = (lfsr >> 1) | (bit << 18);
    return bit;
  };
  for (let i = 0; i < symbols.length; i++) {
    if (modulation === 'PAM4') {
      const lvl = (nextBit() << 1) | nextBit();
      symbols[i] = lvl === 0 ? -1 : lvl === 1 ? -1 / 3 : lvl === 2 ? 1 / 3 : 1;
    } else {
      symbols[i] = nextBit() ? 1 : -1;
    }
  }

  const sampleLin = (idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= pAfterFFE.length - 1) return 0;
    const f = idxF - i0;
    return pAfterFFE[i0] * (1 - f) + pAfterFFE[i0 + 1] * f;
  };

  const kMin = -10, kMax = 44, kLen = kMax - kMin + 1;
  const yMain = pAfterFFE[peakIdx] || 1e-4;
  const nDfe = dfeEnabled ? dfeTaps.length : 0;

  const kernel = Array.from({ length: ptsPer2UI }, (_, s) => {
    const phaseUI = -1.0 + (2.0 * s) / (ptsPer2UI - 1);
    const row = new Float64Array(kLen);
    for (let ki = 0; ki < kLen; ki++) {
      row[ki] = sampleLin(peakIdx + (phaseUI - (kMin + ki)) * samplesPerUI);
    }
    return row;
  });

  // Deterministic pseudo-Gaussian noise for clean repeatable eye plots
  let nSeed = 1337;
  const randNorm = () => {
    const u1 = ((nSeed = (nSeed * 16807) % 2147483647) / 2147483647);
    const u2 = ((nSeed = (nSeed * 16807) % 2147483647) / 2147483647);
    return Math.sqrt(-2 * Math.log(Math.max(1e-9, u1))) * Math.cos(2 * Math.PI * u2);
  };

  for (let sym = 20; sym < 20 + numUI; sym += 2) {
    const trace = new Float32Array(ptsPer2UI);
    for (let s = 0; s < ptsPer2UI; s++) {
      const phaseUI = -1.0 + (2.0 * s) / (ptsPer2UI - 1);
      const kRow = kernel[s];
      let v = 0;
      for (let ki = 0; ki < kLen; ki++) {
        v += symbols[sym + kMin + ki] * kRow[ki];
      }
      // Nonlinear DFE subtraction using decided symbols for the active symbol interval
      if (nDfe > 0) {
        const activeSymOffset = Math.round(phaseUI); // -1, 0, or +1
        for (let d = 1; d <= nDfe; d++) {
          const pastSym = symbols[sym + activeSymOffset - d];
          v -= dfeTaps[d - 1] * yMain * pastSym;
        }
      }
      // Add subtle scaled post-EQ thermal/ADC noise
      trace[s] = v * halfSwing + randNorm() * postNoiseRmsMv * 0.45;
    }
    traces.push(trace);
  }
  return { traces, ptsPer2UI };
}

// =========================================================================
// RX SERDES SENSITIVITY PROFILES, FEC TARGETS & PRE/POST-FEC BER ENGINE
// =========================================================================

export const FEC_TARGETS = {
  kp4: {
    key: 'kp4',
    name: 'KP4 RS(544,514) FEC (2.4e-4)',
    shortName: 'KP4 FEC',
    berLimit: 2.4e-4,
    log10Limit: Math.log10(2.4e-4),
    qReqPam4: 3.41,
    qReqNrz: 3.49,
    desc: 'IEEE 802.3 100G/200G/400G/800G KP4 pre-FEC threshold (2.4e-4)',
  },
  concat_8023dj: {
    key: 'concat_8023dj',
    name: 'IEEE 802.3dj Concat FEC (1.0e-3)',
    shortName: '802.3dj Concat',
    berLimit: 1.0e-3,
    log10Limit: -3.0,
    qReqPam4: 3.00,
    qReqNrz: 3.09,
    desc: 'IEEE 802.3dj inner Hamming/BCH + outer KP4 concatenated FEC (1.0e-3)',
  },
  pcie6_flit: {
    key: 'pcie6_flit',
    name: 'PCIe Gen6 FLIT FEC (1.0e-6)',
    shortName: 'PCIe6 FLIT',
    berLimit: 1.0e-6,
    log10Limit: -6.0,
    qReqPam4: 4.70,
    qReqNrz: 4.75,
    desc: 'PCIe 6.0 64 GT/s PAM4 lightweight FLIT FEC pre-FEC limit (1.0e-6)',
  },
  raw_1e12: {
    key: 'raw_1e12',
    name: 'Uncoded Raw Link (1.0e-12)',
    shortName: 'Raw 1e-12',
    berLimit: 1.0e-12,
    log10Limit: -12.0,
    qReqPam4: 7.00,
    qReqNrz: 7.03,
    desc: 'Zero-FEC error-free raw link target (1.0e-12)',
  },
};

/**
 * Convert two-sided/one-sided input-referred AFE noise PSD (nV/sqrt(Hz)) into
 * integrated RMS voltage (mVrms) across a 4th-order Bessel-Thomson RX filter
 * with -3dB bandwidth frHz (ENBW ~= 1.03 * frHz).
 */
export function psdToMvRms(psdNvSqrtHz, frHz = 59e9) {
  const psd = Math.max(0, Number(psdNvSqrtHz) || 0);
  const bw = Math.max(1e6, Number(frHz) || 59e9);
  return psd * 1e-6 * Math.sqrt(1.03 * bw);
}

/**
 * Inverse helper: convert integrated RMS noise (mVrms) to equivalent PSD (nV/sqrt(Hz)).
 */
export function mvRmsToPsdNvSqrtHz(mvRms, frHz = 59e9) {
  const v = Math.max(0, Number(mvRms) || 0);
  const bw = Math.max(1e6, Number(frHz) || 59e9);
  return (v * 1e6) / Math.sqrt(1.03 * bw);
}

export const RX_SILICON_SENSITIVITY_PROFILES = {
  broadcom_condor: {
    key: 'broadcom_condor',
    name: 'Broadcom Condor (3nm 224G PAM4 DSP Class)',
    badge: '3nm 224G',
    slicerSensMvPpd: 4.5,   // Modeled 3nm Condor differential slicer dead-zone / sensitivity floor (mVppd)
    rxNoiseRmsMv: 2.1,      // Ultra-low-noise 3nm AFE input-referred RMS noise (mVrms)
    noiseMode: 'mvrms',     // 'mvrms' or 'psd' (nV/sqrt(Hz))
    noisePsdNvSqrtHz: 8.5,  // Equivalent PSD at fr = 59 GHz (~2.10 mVrms)
    adcEnob: 6.8,           // High-speed 3nm TI-SAR ADC ENOB
    rxJitterFs: 115,        // Internal CDR/sampling RMS random jitter (fs)
    rxDjMui: 18,            // RX deterministic jitter / DCD + sampler skew (mUI pp)
    mlsdEnabled: true,      // Condor DSP MLSD / Viterbi sequence detector enabled
    mlsdGainDb: 1.2,        // Effective MLSD distance gain over hard 1-tap DFE (dB)
    implPenaltyDb: 1.0,     // Silicon implementation penalty (dB)
    fecTarget: 'kp4',       // Default FEC compliance target
    builtIn: true,
    notes: 'Modeled 3nm Broadcom Condor 212.5/226G PAM4 ADC+DSP+MLSD receiver sensitivity profile (editable & saveable for exact NDA datasheet values).',
  },
  marvell_nova: {
    key: 'marvell_nova',
    name: 'Marvell Spica / Nova Class (224G PAM4 DSP)',
    badge: '5nm/3nm 224G',
    slicerSensMvPpd: 5.0,
    rxNoiseRmsMv: 2.3,
    noiseMode: 'mvrms',
    noisePsdNvSqrtHz: 9.3,
    adcEnob: 6.6,
    rxJitterFs: 125,
    rxDjMui: 20,
    mlsdEnabled: true,
    mlsdGainDb: 1.0,
    implPenaltyDb: 1.1,
    fecTarget: 'kp4',
    builtIn: true,
    notes: 'Modeled 224G PAM4 coherent/DSP optical & electrical SerDes class (editable for exact vendor datasheet parameters).',
  },
  broadcom_peregrine: {
    key: 'broadcom_peregrine',
    name: 'Broadcom Peregrine (5nm 112G PAM4 DSP Class)',
    badge: '5nm 112G',
    slicerSensMvPpd: 6.0,
    rxNoiseRmsMv: 2.8,
    noiseMode: 'mvrms',
    noisePsdNvSqrtHz: 11.4,
    adcEnob: 6.3,
    rxJitterFs: 155,
    rxDjMui: 25,
    mlsdEnabled: false,
    mlsdGainDb: 0.0,
    implPenaltyDb: 1.3,
    fecTarget: 'kp4',
    builtIn: true,
    notes: 'Modeled 5nm Broadcom Peregrine 112G PAM4 ADC+DSP receiver sensitivity profile.',
  },
  ieee_8023dj_ref: {
    key: 'ieee_8023dj_ref',
    name: 'IEEE 802.3dj Reference RX (Conservative Spec)',
    badge: 'Spec Ref',
    slicerSensMvPpd: 8.0,
    rxNoiseRmsMv: 3.2,
    noiseMode: 'mvrms',
    noisePsdNvSqrtHz: 13.0,
    adcEnob: 6.5,
    rxJitterFs: 180,
    rxDjMui: 30,
    mlsdEnabled: false,
    mlsdGainDb: 0.0,
    implPenaltyDb: 1.5,
    fecTarget: 'kp4',
    builtIn: true,
    notes: 'Conservative IEEE 802.3dj specification compliance reference receiver.',
  },
};

/**
 * High-precision log10(Q(x)) where Q(x) = 0.5 * erfc(x / sqrt(2)) for x >= 0.
 * Avoids floating-point underflow down to Q ~ 1e-300!
 */
export function log10Q(x) {
  if (!Number.isFinite(x)) return -30;
  if (x <= 0) return Math.log10(0.5 + 0.5 * Math.min(1, Math.abs(x) * 0.4));
  if (x < 6.0) {
    // Abramowitz & Stegun 7.1.26 erfc approximation (max error < 1.5e-7)
    const z = x / Math.SQRT2;
    const t = 1 / (1 + 0.3275911 * z);
    const poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    const erfcVal = poly * Math.exp(-z * z);
    return Math.log10(Math.max(1e-300, 0.5 * erfcVal));
  }
  // Exact asymptotic expansion in log10 domain for x >= 6
  const x2 = x * x;
  const corr = Math.max(0.5, 1 - 1 / x2 + 3 / (x2 * x2));
  const lnQ = -0.5 * x2 - Math.log(x * Math.sqrt(2 * Math.PI)) + Math.log(corr);
  return lnQ / Math.LN10;
}

function logGamma(z) {
  // Lanczos approximation for log(Gamma(z))
  const g = 7;
  const p = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
  ];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
  z -= 1;
  let x = p[0];
  for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}

/**
 * Compute Post-FEC BER for IEEE 802.3 KP4 RS(544, 514, t=15) 10-bit symbol Reed-Solomon FEC
 */
export function computePostFecKP4Log10Ber(preFecBer, burstFactor = 1.15) {
  if (preFecBer <= 1e-12) return -30;
  if (preFecBer >= 0.05) return Math.log10(preFecBer);
  // 10-bit RS symbol error probability (accounting mildly for DFE error correlation)
  const pSym = Math.min(0.99, 1 - Math.pow(1 - Math.min(0.49, preFecBer), 10 / Math.max(1, Math.sqrt(burstFactor))));
  const N = 544, t = 15;
  const lnN = logGamma(N + 1);
  const lnPs = Math.log(Math.max(1e-300, pSym));
  const ln1mPs = Math.log(Math.max(1e-300, 1 - pSym));

  // Sum binomial tail P(K > t) in log space using log-sum-exp for k = 16..60
  let maxLn = -Infinity;
  const terms = [];
  for (let k = t + 1; k <= Math.min(N, t + 45); k++) {
    const lnTerm = lnN - logGamma(k + 1) - logGamma(N - k + 1) + k * lnPs + (N - k) * ln1mPs;
    terms.push(lnTerm);
    if (lnTerm > maxLn) maxLn = lnTerm;
  }
  let sumExp = 0;
  for (const lt of terms) sumExp += Math.exp(Math.max(-700, lt - maxLn));
  const lnFrameErr = Math.min(0, maxLn + Math.log(Math.max(1e-300, sumExp)));
  // Approximate bit error rate given uncorrectable codeword (~16 symbol errors * ~1.5 bit/sym / 5440 bits)
  const log10Ber = (lnFrameErr + Math.log(24 / 5440)) / Math.LN10;
  return Math.max(-30, Math.min(0, log10Ber));
}

export function formatBerScientific(log10Val) {
  if (!Number.isFinite(log10Val)) return '--';
  if (log10Val <= -18) return '< 1.0e-18';
  if (log10Val >= -0.3) return '> 5.0e-1';
  const exp = Math.floor(log10Val);
  const mant = Math.pow(10, log10Val - exp);
  return `${mant.toFixed(1)}e${exp}`;
}

/**
 * Full Pre-FEC & Post-FEC BER Estimation + Horizontal Bathtub Curve
 * with Dual-Dirac Deterministic Jitter (DJ) + Random Jitter (RJ) + configurable RX SerDes & FEC Target.
 */
export function computeBerEstimation(rxRes, tdTx, txCfg, rxCfg, sensCfg) {
  const { modulation = 'PAM4', txSwingMv = 800 } = txCfg;
  const { uiSec, uiPs, samplesPerUI } = tdTx;
  const {
    slicerSensMvPpd = 4.5,
    rxJitterFs = 115,
    rxDjMui = 0,
    mlsdEnabled = true,
    mlsdGainDb = 1.2,
    implPenaltyDb = 1.0,
    fecTarget = 'kp4',
  } = sensCfg;

  const targetSpec = FEC_TARGETS[fecTarget] || FEC_TARGETS.kp4;
  const halfSwing = txSwingMv * 0.5;
  const levelDiv = modulation === 'PAM4' ? 3 : 1;
  const sigmaX2 = modulation === 'PAM4' ? 5 / 9 : 1.0;
  const pAfterFFE = rxRes.pAfterFFE;
  const peakIdx = rxRes.peakFfeIdx;
  const yMainPeak = Math.max(1e-6, pAfterFFE[peakIdx]);
  const dfeTaps = rxCfg.dfeEnabled ? rxRes.dfeTaps : [];

  const sampleLin = (arr, idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= arr.length - 1) return 0;
    const f = idxF - i0;
    return arr[i0] * (1 - f) + arr[i0 + 1] * f;
  };

  // DFE burst error propagation multiplier (reduced when MLSD is active)
  const dfeSum = dfeTaps.reduce((a, b) => a + Math.abs(b), 0);
  const dfeBurstMult = mlsdEnabled ? (1 + 0.15 * dfeSum) : (1 + 0.55 * dfeSum);

  // Combined implementation penalty & MLSD coding gain factor on effective noise RMS
  const netPenaltyLin = Math.pow(10, (implPenaltyDb - (mlsdEnabled ? mlsdGainDb : 0)) / 20);
  const sensHalfMv = slicerSensMvPpd * 0.5;
  const rjUI = (rxJitterFs * 1e-15) / Math.max(1e-13, uiSec);
  const djUI = Math.max(0, Math.min(0.45, (Number(rxDjMui) || 0) * 1e-3));
  const grayMult = (modulation === 'PAM4' ? 0.75 : 1.0) * dfeBurstMult;

  // Evaluate intrinsic (RJ + noise + residual ISI) BER at any normalized phase offset
  const evalIntrinsic = (phaseUI) => {
    const cIdx = peakIdx + phaseUI * samplesPerUI;
    const mVal = sampleLin(pAfterFFE, cIdx);
    const halfEyeMv = (mVal / levelDiv) * halfSwing;
    const effHalfEyeMv = Math.max(0, halfEyeMv - sensHalfMv);

    // Residual ISI RMS at this sampling phase (after DFE cancellation)
    const isiPostMax = Math.max(48, (rxCfg.ffePostTaps || 9) + 12);
    let isiVarNorm = 0;
    for (let k = -12; k <= isiPostMax; k++) {
      if (k === 0) continue;
      let v = sampleLin(pAfterFFE, cIdx + k * samplesPerUI);
      if (k >= 1 && k <= dfeTaps.length) v -= dfeTaps[k - 1] * yMainPeak;
      isiVarNorm += sigmaX2 * v * v;
    }
    const isiRmsMv = Math.sqrt(isiVarNorm) * halfSwing;

    // Timing jitter to voltage noise conversion via local pulse slope dv/dUI
    const dv = (sampleLin(pAfterFFE, cIdx + 0.08 * samplesPerUI) - sampleLin(pAfterFFE, cIdx - 0.08 * samplesPerUI)) / 0.16;
    const jitterRmsMv = Math.abs(dv) * Math.sqrt(sigmaX2) * rjUI * halfSwing;

    // Total effective slicer noise RMS (mV)
    const sigmaTotMv = Math.hypot(rxRes.postNoiseRmsMv, isiRmsMv, jitterRmsMv) * netPenaltyLin;
    const qEff = effHalfEyeMv / Math.max(1e-5, sigmaTotMv);

    // Gray-coded PAM4 BER = (3/4) * Q(qEff) * dfeBurstMult; NRZ BER = Q(qEff) * dfeBurstMult
    const log10Ber = Math.min(-0.301, log10Q(qEff) + Math.log10(grayMult));
    const ber = Math.pow(10, Math.max(-300, log10Ber));

    return { phaseUI, halfEyeMv, effHalfEyeMv, sigmaTotMv, qEff, log10Ber, ber };
  };

  // Dual-Dirac Deterministic Jitter convolution:
  // BER_DD(tau) = 0.5 * BER_0(tau - DJ/2) + 0.5 * BER_0(tau + DJ/2) in log-sum-exp space
  const evalAtPhase = (phaseUI) => {
    if (djUI <= 1e-6) return evalIntrinsic(phaseUI);
    const pL = evalIntrinsic(phaseUI - 0.5 * djUI);
    const pR = evalIntrinsic(phaseUI + 0.5 * djUI);
    const pC = evalIntrinsic(phaseUI);
    const maxLog = Math.max(pL.log10Ber, pR.log10Ber);
    const sumTerm = 0.5 * (
      Math.pow(10, Math.max(-50, pL.log10Ber - maxLog)) +
      Math.pow(10, Math.max(-50, pR.log10Ber - maxLog))
    );
    const log10Ber = Math.min(-0.301, maxLog + Math.log10(Math.max(1e-300, sumTerm)));
    const ber = Math.pow(10, Math.max(-300, log10Ber));
    const qEff = Math.min(pL.qEff, pR.qEff);
    return {
      phaseUI,
      halfEyeMv: Math.min(pL.halfEyeMv, pR.halfEyeMv),
      centerHalfEyeMv: pC.halfEyeMv,
      effHalfEyeMv: Math.min(pL.effHalfEyeMv, pR.effHalfEyeMv),
      sigmaTotMv: Math.max(pL.sigmaTotMv, pR.sigmaTotMv),
      qEff,
      log10Ber,
      ber,
    };
  };

  // Sweep 41 phases across [-0.5 UI, +0.5 UI] for the Horizontal BER Bathtub Curve
  const nPts = 41;
  const bathtub = [];
  let best = null;
  for (let i = 0; i < nPts; i++) {
    const phaseUI = -0.5 + i / (nPts - 1);
    const pt = evalAtPhase(phaseUI);
    bathtub.push(pt);
    if (!best || pt.log10Ber < best.log10Ber) best = pt;
  }

  const opt = best;
  const log10PreBer = opt.log10Ber;
  const preFecBer = opt.ber;
  const log10PostKp4 = computePostFecKP4Log10Ber(preFecBer, dfeBurstMult);
  // IEEE 802.3dj Concatenated Inner+Outer FEC (Hamming/BCH + KP4) has ~1.5 dB extra coding gain (threshold ~1e-3)
  const preBerConcatEquiv = Math.pow(10, Math.min(-0.3, log10Q(opt.qEff * 1.18) + Math.log10(grayMult)));
  const log10PostConcat = computePostFecKP4Log10Ber(preBerConcatEquiv, 1.05);

  // Horizontal Bathtub Eye Opening width at target BER levels
  const widthAtLogBer = (targetLog) => {
    let left = null, right = null;
    for (let i = 0; i < bathtub.length; i++) {
      if (bathtub[i].log10Ber <= targetLog) {
        if (left === null) left = i;
        right = i;
      }
    }
    if (left === null) return 0;
    return (bathtub[right].phaseUI - bathtub[left].phaseUI);
  };

  const widthAt1e4UI = widthAtLogBer(FEC_TARGETS.kp4.log10Limit);  // KP4 FEC limit 2.4e-4
  const widthAt1e6UI = widthAtLogBer(-6.0);
  const widthAt1e12UI = widthAtLogBer(-12.0);
  const widthAtTargetUI = widthAtLogBer(targetSpec.log10Limit);

  // Required Q for KP4 and active FEC target
  const qReqKp4 = modulation === 'PAM4' ? FEC_TARGETS.kp4.qReqPam4 : FEC_TARGETS.kp4.qReqNrz;
  const qReqTarget = modulation === 'PAM4' ? targetSpec.qReqPam4 : targetSpec.qReqNrz;
  const snrMarginKp4Db = 20 * Math.log10(Math.max(1e-4, opt.qEff) / qReqKp4);
  const snrMarginTargetDb = 20 * Math.log10(Math.max(1e-4, opt.qEff) / qReqTarget);
  const qFactorDb = 20 * Math.log10(Math.max(1e-4, opt.qEff));

  // FEC Compliance Verdict relative to selected target
  const targetPass = log10PreBer <= targetSpec.log10Limit;
  let status = 'FAIL';
  if (log10PreBer <= -12.0) status = 'ERROR-FREE RAW';
  else if (targetPass) status = `${targetSpec.shortName.toUpperCase()} PASS`;
  else if (log10PreBer <= -3.0 && targetSpec.key !== 'concat_8023dj') status = 'FAIL TARGET';

  return {
    optPhaseUI: opt.phaseUI,
    halfEyeMv: opt.halfEyeMv,
    fullEyeMv: opt.halfEyeMv * 2,
    slicerSensMvPpd,
    rxDjMui: djUI * 1e3,
    sensMarginMvPpd: Math.max(0, opt.halfEyeMv * 2 - slicerSensMvPpd),
    sigmaTotMv: opt.sigmaTotMv,
    qEff: opt.qEff,
    qFactorDb,
    log10PreBer,
    preFecBer,
    preFecStr: formatBerScientific(log10PreBer),
    log10PostKp4,
    postKp4Str: formatBerScientific(log10PostKp4),
    log10PostConcat,
    postConcatStr: formatBerScientific(log10PostConcat),
    snrMarginKp4Db,
    snrMarginTargetDb,
    fecTargetKey: targetSpec.key,
    fecTargetName: targetSpec.name,
    fecTargetShort: targetSpec.shortName,
    fecTargetBer: targetSpec.berLimit,
    fecTargetLog10Ber: targetSpec.log10Limit,
    targetPass,
    widthAt1e4UI,
    widthAt1e4Ps: widthAt1e4UI * uiPs,
    widthAt1e6UI,
    widthAt1e12UI,
    widthAt1e12Ps: widthAt1e12UI * uiPs,
    widthAtTargetUI,
    widthAtTargetPs: widthAtTargetUI * uiPs,
    status,
    bathtub,
  };
}
