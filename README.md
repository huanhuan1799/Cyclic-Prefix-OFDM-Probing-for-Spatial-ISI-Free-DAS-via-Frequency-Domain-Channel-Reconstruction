# Cyclic-Prefix OFDM Probing for Spatial-ISI-Free DAS

We model distributed Rayleigh backscatter as a **finite-memory multipath channel**, with one tap per range bin. In [1], we prove that CP removal, one-tap frequency-domain equalization, and an inverse DFT can recover each tap **without waveform-induced spatial inter-symbol interference (ISI)**.

This repository provides MATLAB code and raw measurements for [1], accepted for publication in the *Journal of Lightwave Technology* (JLT). One CP-OFDM waveform carries image data and probes **5.2 km of fiber**. The recordings capture a **500 Hz** vibration near **80 m** at **1 V** and **5 V** PZT drive levels.

**If you use this code or the measurement data in your research, please cite all three papers listed below.** [References and BibTeX](#references-and-bibtex)

## Reproduce the sensing results (Section V of [1])

Download both raw CSV files from **Assets** in [Release v1.0.0](https://github.com/huanhuan1799/Cyclic-Prefix-OFDM-Probing-for-Spatial-ISI-Free-DAS-via-Frequency-Domain-Channel-Reconstruction/releases/tag/v1.0.0). The filenames contain `500hz1v` for 1 V and `500hz5v` for 5 V.

Tested with **MATLAB R2025a** and **Signal Processing Toolbox**. Set the Current Folder to a writable directory containing both scripts, `Soochow.png`, and the two CSV files.

1. Run [`ISACSigTx0608for5200.m`](ISACSigTx0608for5200.m) to generate the transmit waveform and save the receiver reference.
2. Run [`OFDM_DAS_UsedFinal.m`](OFDM_DAS_UsedFinal.m) for **1 V**. For **5 V**, replace `500hz1v` with `500hz5v` in `cfg.rxCsv` and rerun the script.

## Licenses

- **MATLAB code** — Both `.m` scripts are available under the [MIT License](LICENSE).
- **Raw measurements** — The two CSV files in [Release v1.0.0](https://github.com/huanhuan1799/Cyclic-Prefix-OFDM-Probing-for-Spatial-ISI-Free-DAS-via-Frequency-Domain-Channel-Reconstruction/releases/tag/v1.0.0) are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [data attribution instructions](DATA_LICENSE.md).
- **Image** — `Soochow.png` is excluded from both licenses.

## References and BibTeX

Papers [2] and [3] have been submitted for publication. All three citations refer to the arXiv preprints.

### [1] Spatial-ISI-free channel reconstruction

Huan Huang, Zhiyang Xue, Ziang Chen, Zhongxing Tian, Dongdong Zou, Gangxiang Shen, and Yi Cai. “Cyclic-Prefix OFDM Probing for Spatial-ISI-Free Distributed Acoustic Sensing via Frequency-Domain Channel Reconstruction.” 2026. [arXiv:2606.19724v2](https://arxiv.org/abs/2606.19724v2)

For a blockwise quasi-static $M$-tap channel, the proof assumes $N \ge M$ useful samples, a cyclic prefix of length $L_{\mathrm{CP}} \ge M-1$, and known, nonzero symbols on all subcarriers.

### [2] From CP-OFDM to continuous DMT

Huan Huang, Ziang Chen, Zhiyang Xue, Dongdong Zou, and Yi Cai. “A Continuous Payload-Bearing Discrete Multitone Modulation Framework for Fiber-Optic Integrated Sensing and Communication.” 2026. [arXiv:2608.29020v2](https://arxiv.org/abs/2608.29020v2)

Paper [2] extends the shared-waveform approach of [1] to continuous, payload-bearing DMT for fiber-optic sensing and communication.

### [3] Frequency diversity for fading suppression

Ziang Chen, Zhiyang Xue, Huan Huang, Yuhan Jiang, Dongdong Zou, Gangxiang Shen, and Yi Cai. “Fading Suppression in Distributed Acoustic Sensing Using Frequency-Domain Replica Reconstruction and Noise-Whitened Principal Component Combining.” 2026. [arXiv:2610.34224](https://arxiv.org/abs/2610.34224)

Both [1] and [2] use the frequency-diversity algorithm in [3] to suppress Rayleigh fading.

<details>
<summary>Copy BibTeX for all three papers</summary>

```bibtex
@misc{huang2026cpofdm,
  author        = {Huan Huang and Zhiyang Xue and Ziang Chen and Zhongxing Tian and Dongdong Zou and Gangxiang Shen and Yi Cai},
  title         = {Cyclic-Prefix {OFDM} Probing for Spatial-{ISI}-Free Distributed Acoustic Sensing via Frequency-Domain Channel Reconstruction},
  year          = {2026},
  eprint        = {2606.19724v2},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SP},
  doi           = {10.48550/arXiv.2606.19724},
  url           = {https://arxiv.org/abs/2606.19724v2}
}

@misc{huang2026continuousdmt,
  author        = {Huan Huang and Ziang Chen and Zhiyang Xue and Dongdong Zou and Yi Cai},
  title         = {A Continuous Payload-Bearing Discrete Multitone Modulation Framework for Fiber-Optic Integrated Sensing and Communication},
  year          = {2026},
  eprint        = {2608.29020v2},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SP},
  doi           = {10.48550/arXiv.2608.29020},
  url           = {https://arxiv.org/abs/2608.29020v2}
}

@misc{chen2026fading,
  author        = {Ziang Chen and Zhiyang Xue and Huan Huang and Yuhan Jiang and Dongdong Zou and Gangxiang Shen and Yi Cai},
  title         = {Fading Suppression in Distributed Acoustic Sensing Using Frequency-Domain Replica Reconstruction and Noise-Whitened Principal Component Combining},
  year          = {2026},
  eprint        = {2610.34224},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SP},
  doi           = {10.48550/arXiv.2610.34224},
  url           = {https://arxiv.org/abs/2610.34224}
}
```

</details>
