# Photoacoustic imaging simulator (2D)

Simulate signals of light-absorbing objects at a line detector, rebuild the image, and separate two absorbers.

![Output of the example](example.png)

## Background

A short light pulse heats absorbers slightly; they expand and send out ultrasound. The arrival times form an image. Pictures at several wavelengths can be separated into, for example, two dyes or blood oxygenation states.

## Requirements

- Tested with MATLAB R2024b (24.2) on Windows 11. No toolbox is needed.
- Everything else is in this repository.

## How to run

1. Download this repository and open it as the current folder in MATLAB.
2. Type:

```matlab
test_tool      % checks the installation, prints PASS
run_example    % runs the example and draws the figure
```

The example runs the full chain for two absorbers and prints the separation contrast.

## Files

| File | Content |
|---|---|
| `example.png` | figure made by the example |
| `pa_forward.m` | Photoacoustic signals of a 2D initial pressure map. |
| `pa_reconstruct.m` | Image of nz rows from line-detector data by Fourier inversion. |
| `run_example.m` | example |
| `test_tool.m` | automatic checks |
| `unmix.m` | Non-negative absorber amounts from multi-wavelength absorption images. |

## Functions: inputs and outputs

```text
s = pa_forward(p0,dx,c,t,nsens,pad)
  PA_FORWARD  Photoacoustic signals of a 2D initial pressure map.
     Exact solution of the wave equation in a uniform medium: every spatial frequency
     k of p0 oscillates as cos(c*k*t). Row 1 of p0 lies next to the detector line.
     p0 (depth x lateral), dx pixel (m), c speed of sound (m/s), t times (s)
     nsens detector columns (default all); pad zero padding in pixels (default: far
     enough that no wrapped wave arrives). s size [nt nsens].

r = pa_reconstruct(s,dx,c,t,nz,Nx)
  PA_RECONSTRUCT  Image of nz rows from line-detector data by Fourier inversion.
     For every lateral frequency kx the signal is a cosine integral over depth
     frequencies kz with w = c*sqrt(kx^2+kz^2); inverting it is exact for an infinite
     detector line. A finite line loses the waves that miss it: steep edges fade and
     amplitudes come out low (limited-view artefacts). t must be evenly spaced from 0.
     Nx lateral transform length (default: twice the detector, i.e. zero padding)

c = unmix(A,S)
  UNMIX  Non-negative absorber amounts from multi-wavelength absorption images.
     A size [nz nx nw]; S size [nw ncomp], absorption spectrum of each component
```

## Checks

Exact plane-wave solution; arrival time and spreading of a small source; exact inversion for an infinite detector line; unmixing.

## Limits

Uniform sound speed, ideal point detectors, no acoustic loss, equal illumination. A finite line gives weaker, smeared edges, as in real scanners. Spectra in the example are models, not measurements.

## Origin

- Author: G. Alagappan
- Original codes: 2025-05-25 to 2026-06-29
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2025-05-25 to 2026-06-29; rewritten or packaged in December 2026.

## Please cite

No paper was found that describes exactly this code. If you use it, please cite this repository and, where it fits, the related work:

- G. Alagappan, L. S. Ann, X. Yingzhi, Z. Liang Li, and M. Olivo, "Synthetic Vascularized Digital Skin Phantoms", Scientific Data (submitted).
- G. Alagappan, W. Jingyi, Z. Zesheng, and M. Olivo, "Dark Field Photo-acoustics Imaging for Asian Skin", IEEE Transactions on Medical Imaging (submitted).

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
