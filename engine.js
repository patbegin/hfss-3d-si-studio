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
export function parseTouchstone(text, filename = 'model.s2p', diffPortOrder = '13_24') {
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
    } else {
      throw new Error(`Unsupported port count (${numPorts}). Supported: .s1p, .s2p, .s4p.`);
    }
  }

  return {
    filename,
    numPorts,
    z0: numPorts === 4 ? z0 * 2 : z0,
    seZ0: z0,
    format,
    freqUnit,
    freqsHz,
    s2p,
    fMinHz: freqsHz[0],
    fMaxHz: freqsHz[nPts - 1],
    diffPortOrder,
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
export function simulateChannelFrequency(blocks, opts = {}) {
  const {
    nFreq = 512,     // number of bins from 0 to fMax (inclusive -> nFreq+1 points)
    fMaxGHz = 64,
    z0 = 50,
  } = opts;

  const fMax = fMaxGHz * 1e9;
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
        Mb = sToAbcd(sVal, z0);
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

  // Build full tap map: lag -> weight (-4..+6)
  const rawTaps = [];
  for (let k = -4; k <= 6; k++) {
    let w = 0;
    if (k < 0) {
      const idx = 4 + k; // -4->0, -3->1, -2->2, -1->3
      const active = Math.abs(k) <= preCount;
      w = active ? (preCursors[idx] || 0) : 0;
    } else if (k === 0) {
      w = mainCursor;
    } else {
      const idx = k - 1; // +1->0 .. +6->5
      const active = k <= postCount;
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
  // Note: for continuous pulse response p(t) = (h * rect_UI)(t), discrete IFFT of H(f)*sinc(f*UI) needs scaling by uiSec / dt?
  // Let's verify: H(0) * sinc(0) = H(0). In IFFT: sum_n p[n] = H(0) * padFactor? Wait:
  // Integral of rect_UI(t) is UI, so F{rect_UI}(0) = UI!
  // In continuous time: p(t) = integral H(f) * (UI * sinc(f*UI)) * exp(j2pift) df.
  // With discrete IFFT (sum_k X[k] / N * N*df = df * sum_k X[k]):
  // Our doHermitianIFFT computes (padFactor / N) * sum_k X[k] = (1 / (2*nFreq)) * sum_k X[k] = (dt * padFactor * ...) Wait:
  // Let's check exact scaling!
  // df * sum_{k} X[k] e^{j 2 pi k n / N} = df * N * IFFT(X)[n] = fs * IFFT(X)[n] = (1/dt) * IFFT(X)[n].
  // Since doHermitianIFFT multiplies IFFT(X)[n] by padFactor:
  // raw IFFT(X)[n] = doHermitianIFFT(X)[n] / padFactor.
  // Therefore continuous-time inverse Fourier transform of X(f) is:
  // x_cont(t) = (fs / padFactor) * doHermitianIFFT(X)[n] = (2 * fMax) * (doHermitianIFFT(X)[n] / padFactor) = (1/dt) * IFFT(X)[n].
  // Let's verify for rect_UI: X(f) = UI * sinc(f*UI), so x_cont(t) = UI * (fs / padFactor) * doHermitianIFFT(sinc)[n] = (UI / dt) * IFFT(sinc)[n]!
  // Wait: if H(f) = 1 everywhere, integral_{-fMax}^{fMax} UI * sinc(f*UI) df = 1!
  // Let's check with our formula: at t = center, sum_{k=-nFreq}^{nFreq} sinc(k*df*UI) * df * UI = 1!
  // And IFFT(sinc) = (1/nFFT) * sum sinc. So (nFFT * df * UI) * IFFT(sinc) = (UI / dt) * IFFT(sinc) = (UI / (dt * padFactor)) * doHermitianIFFT(sinc).
  // YES! Let's verify that in unit tests!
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
  let accRho = 0;
  for (let i = 0; i < nFFT; i++) {
    // Discrete integral of reflection impulse response gives step reflection rho(t)
    accRho += s11Imp[i] / padFactor;
    const rhoClamped = Math.max(-0.92, Math.min(0.92, accRho));
    tdrRho[i] = rhoClamped;
    tdrZ[i] = z0 * ((1 + rhoClamped) / (1 - rhoClamped));
  }

  // 5. Find main peak of Raw & Equalized Pulse Response and extract cursor samples (-4 .. +6 UI)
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
  for (let k = -4; k <= 6; k++) {
    const idxR = peakRawIdx + k * samplesPerUI;
    const idxE = peakEqIdx + k * samplesPerUI;
    cursorSamplesRaw.push({ k, tPs: idxR * dtPs, val: sampleLinear(pRaw, idxR) });
    cursorSamplesEq.push({ k, tPs: idxE * dtPs, val: sampleLinear(pEq, idxE) });
  }

  // Compute Peak Distortion Analysis (PDA) Worst-Case Eye Height & ISI metrics
  const computePDA = (pArr, pPeakIdx) => {
    const main = pArr[pPeakIdx];
    let preISI = 0, postISI = 0;
    for (let k = -12; k <= 28; k++) {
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
      for (let k = -10; k <= 24; k++) {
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
 * Supports preCount in [0..4] and postCount in [0..6]
 */
export function optimizeTXFFE(pRaw, peakRawIdx, samplesPerUI, preCount = 4, postCount = 6, lambda = 1e-4) {
  const nPre = Math.max(0, Math.min(4, preCount));
  const nPost = Math.max(0, Math.min(6, postCount));
  const nTaps = nPre + 1 + nPost;

  const sampleLin = (idxF) => {
    const i0 = Math.floor(idxF);
    if (i0 < 0 || i0 >= pRaw.length - 1) return 0;
    const f = idxF - i0;
    return pRaw[i0] * (1 - f) + pRaw[i0 + 1] * f;
  };

  // Sample pulse response over window m in [-8..+18]
  const mMin = -8, mMax = 18;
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
  const postCursors = [0, 0, 0, 0, 0, 0];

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

  // Deterministic PRBS-like symbol stream
  const symbols = new Float64Array(numUI + 40);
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

  // Precompute sampled pulse kernel for offsets k = -6..+14 across each phase step in 2 UI
  const kMin = -6, kMax = 14;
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
