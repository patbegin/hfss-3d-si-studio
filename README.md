# HFSS-3D SI Studio

Interactive **3D High-Speed Electromagnetic & Channel Simulator** built with pure HTML5 Canvas 3D rendering, causal microwave transmission-line & discontinuity physics, Touchstone S-parameter cascading, 11-tap TX FFE equalization, and IFFT time-domain analysis.

## Features

- **3D EM Modeler (HFSS-Style Viewport)**: Orbit/pan/zoom 3D PCB stackup (substrate dielectrics, reference ground planes, launch pads, plated via barrels, via capture pads, antipad clearances, backdrill stubs, differential traces, and 3D high-speed connector) with animated 3D `|E|`-field wave propagation and toggleable FEM tetrahedral mesh wireframe.
- **Touchstone S-Parameter Import (`.s1p`, `.s2p`, `.s4p`)**: Import measured or EM-extracted S-parameter models per channel feature (Pad, Via/Via Pad/Clearance, Antipad Clearance, Trace, Connector) with 4-port differential mixed-mode (`SDD`) conversion and custom `.obj` 3D connector mesh upload.
- **11-Tap TX FFE Equalizer (`4 Pre + Main + 6 Post`)**: Up to 4 pre-cursors (`c(-4)`..`c(-1)`), main cursor `c(0)`, and up to 6 post-cursors (`c(+1)`..`c(+6)`) with TX swing normalization ($\sum |c_k| = 1$) and one-click MMSE auto-optimization.
- **Channel Impulse Response & Time/Frequency Plots**:
  - Causal 4x oversampled Radix-2 Hermitian IFFT **Channel Impulse Response $h(t)$** and **Single-Bit Pulse Response $p(t)$** with `-4..+6 UI` cursor markers and ISI breakdown table.
  - **S-Parameters (dB)**: Composite $S_{21}$, equalized $S_{21,\text{eq}}$, return loss $S_{11}$, and TX FFE response $H_{\text{FFE}}(f)$.
  - **TDR Impedance $Z(t)$** profile.
  - **Eye Diagrams (NRZ / PAM4)**: Raw vs. TX FFE Equalized side-by-side eye diagrams.

## Local Tests

```bash
node test_engine.mjs
```
