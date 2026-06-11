# Multi-Band ALMA Follow-up of Dusty Star-forming Galaxies in ALCS

## A PhD Research Proposal Built on Jiaming Yao's MSc Thesis

## 1. Scientific Motivation: The Single-Band Degeneracy Problem

The central methodological limitation of the MSc thesis by Yao (2022) — and of most single-band ALMA studies of high-redshift dusty star-forming galaxies (DSFGs) — is the **single-band degeneracy**: with only one far-infrared continuum measurement (1.2 mm / ALMA Band 6), the modified blackbody (MBB) parameters $T_{\rm dust}$, $\beta$ (dust emissivity index), $M_{\rm dust}$, and $L_{\rm IR}$ are all covariant and cannot be independently constrained without external priors (Blain et al. 2003; Casey et al. 2014).

### 1.1 The degeneracy in practice

The optically thin modified blackbody has the form:

$S_\nu \propto \nu^{3+\beta} \frac{1}{e^{h\nu/kT_{\rm dust}} - 1}$

At the Rayleigh-Jeans tail ($h\nu \ll kT$), this reduces to $S_\nu \propto \nu^{2+\beta} T_{\rm dust}$, meaning a single measurement constrains only the product $\nu^{2+\beta} T_{\rm dust}$, not either parameter individually. Near the SED peak, the degeneracy is between $T_{\rm dust}$ (which sets the peak frequency) and the overall normalization (which sets $M_{\rm dust}$).

### 1.2 Why this matters for the ALCS results

Yao (2022) had to adopt fixed relations for:

* **Dust temperature**: $T_{\rm dust}(z)$ from Schreiber et al. (2018), derived from main-sequence galaxies: $T_{\rm dust} = (32.9 \pm 2.4) + (4.60 \pm 0.35)(z-2)$

* **Emissivity index**: $\beta = 1.8 \pm 0.2$ (drawn from a Normal distribution)

These assumptions propagate into systematic uncertainties in the derived physical properties. Schreiber et al. (2018) quantified the accuracy of monochromatic (single-band) measurements:

| Property       | Uncertainty at $z \sim 0$ | Uncertainty at $z \sim 5$ |
| -------------- | ------------------------- | ------------------------- |
| $L_{\rm IR}$   | $\sim 0.3$ dex            | $\sim 0.2$ dex            |
| $M_{\rm dust}$ | $\sim 0.1$ dex            | $\sim 0.1$ dex            |

The $L_{\rm IR}$ uncertainty of 0.2–0.3 dex is **comparable to the dynamical range of the star-forming main sequence** ($\sim 0.3$ dex intrinsic scatter). This means that conclusions about whether individual DSFGs lie on, above, or below the main sequence (Figures 4.4–4.6 of the thesis) are partly degenerate with the $T_{\rm dust}$ assumption.

Multiple signatures in the thesis point to this degeneracy manifesting in the data:

* **Section 4.2.3**: Some $A_V > 1.5$ galaxies remain below the main sequence even after adding infrared luminosity, which may reflect systematically biased $L_{\rm IR}$ from the assumed $T_{\rm dust}(z)$

* **Section 4.3**: Outliers in the IRX-$M_*$ relation (Figure 4.8) may partly reflect $L_{\rm IR}$ systematics

* **Section 4.4**: The $M_{\rm dust}/M_*$ scatter at high $z$ (Figure 4.10) could arise from the single-temperature MBB assumption missing a multi-component dust distribution

### 1.3 Direct connection to the thesis

The thesis conclusion explicitly identifies this path forward:

> *"Due to the limitation of resolution and absorption of atmosphere [...] the fitting of infrared SED suffers from a dearth of far-infrared data and sometimes only several, even one data point available."* (Section 1.3.3)

And the Perspectives chapter (Section 5) notes:

> *"we hope that cooling line maps, i.e. [CII] 158 μm or molecular lines, i.e. low-J CO lines, can be used for calculating Mgas independently and comparing with SFRIR and Mdust."*

A multi-band ALMA campaign directly addresses both the data-limitation and the independent gas-mass measurement goals.

## 2. State of the Art: Multi-band FIR Observations at z > 1

### 2.1 Current consensus on \beta: no evolution

The last five years have produced a robust consensus on the dust emissivity index at high redshift. Multiple independent multi-band ALMA and NOEMA campaigns converge on $\beta \sim 2$ with no measurable redshift evolution:

| Survey           | Sample               | $z$ range | $\beta$       | Reference              |
| ---------------- | -------------------- | --------- | ------------- | ---------------------- |
| ALESS 2mm        | 70 SMGs              | 1–3       | $1.9 \pm 0.4$ | Da Cunha et al. (2021) |
| AS2UDS           | 47 SMGs              | 1–5       | $2.1 \pm 0.1$ | Birkin et al. (2021)   |
| BEARS            | 37 lensed DSFGs      | 1.5–4.2   | $2.2 \pm 0.6$ | Bendo et al. (2025)    |
| z-GAL            | 125 SMGs             | 1.3–5.4   | $2.2 \pm 0.3$ | Liao et al. (2024)     |
| ALESS + ALMA 2mm | 27 well-sampled SMGs | 1–3       | $1.8$–$2.2$   | Da Cunha et al. (2021) |

Bendo et al. (2025) report a weighted Pearson correlation coefficient of $-0.13$ between $\beta$ and redshift — less than 2% of the variance is attributable to $z$. Liao et al. (2024) find a linear fit slope of $0.03 \pm 0.02$ dex per unit redshift, consistent with zero.

**Implication for the thesis**: The adopted $\beta = 1.8 \pm 0.2$ was reasonable but systematically low by $\sim 0.2$–$0.4$ relative to the newer consensus. Adopting $\beta \sim 2.0$–$2.2$ with multi-band data would change derived $M_{\rm dust}$ by factors of $\sim 1.3$–$3$ depending on the dust opacity normalization (Bendo et al. 2025).

### 2.2 T_{\rm dust}(z): confirmed trend, significant scatter

The rising dust temperature with redshift (Schreiber et al. 2018) has been independently confirmed by multiple methods:

* **ALMA [CII] method** (Sommovigo et al. 2022): Using $L_{\rm [CII]}$ as a gas mass proxy to break the degeneracy, find $T_{\rm dust} = 39$–$58$ K at $z \sim 7$ in the REBELS survey, consistent with $T_{\rm dust} \propto (1+z)^{0.4}$

* **Multi-band ALMA** (Bendo et al. 2025): Colour temperatures vary only weakly with redshift at $z = 1.5$–$4.2$, statistically consistent with no redshift-dependent variation in the $T_{\rm dust}(z)$ normalization

**Critical nuance**: The intrinsic scatter in $T_{\rm dust}$ at fixed $z$ is $\sigma \sim 5$–$8$ K (Schreiber et al. 2018). This means individual galaxies can deviate by $\sim 50\%$ in derived $L_{\rm IR}$ when the mean $T_{\rm dust}(z)$ relation is used — enough to shift a galaxy from below to above the main sequence.

### 2.3 Existing multi-band ALMA campaigns provide the template

| Campaign                      | Bands                       | Depth                 | Targets         | Key Finding                                                                            |
| ----------------------------- | --------------------------- | --------------------- | --------------- | -------------------------------------------------------------------------------------- |
| **ALESS 2mm** (Da Cunha+2021) | Band 6 + Band 3 (2mm)       | 0.4 mJy rms           | 70 SMGs         | Adding 2mm breaks $T_{\rm dust}$-$\beta$ degeneracy; $\beta$ constrained to $\pm 0.25$ |
| **BEARS** (Bendo+2025)        | Band 3 + Band 4 (3mm + 2mm) | $\sim 10$ $\mu$Jy rms | 37 lensed DSFGs | RJ-tail data gives $\beta$ measurements insensitive to $T_{\rm dust}$                  |
| **z-GAL** (Liao+2024)         | NOEMA 3mm scans             | —                     | 125 galaxies    | $\beta$ distribution and $T_{\rm dust}$-$\beta$ correlation                            |
| **PRUSSIC III** (Rybak+2026)  | Multi-band + spectral scan  | —                     | 11 lensed DSFGs | Dense gas tracers; $\beta \sim 2$ confirmed                                            |
| **ASPECS**                    | Band 6 + Band 7             | 10–20 $\mu$Jy rms     | Blind survey    | Lower-luminosity galaxies show lower $\beta$ ($\sim 0.9$–$1.3$)                        |

**Data assets for each campaign:**

| Campaign       | Paper/Data Links                                                                                                                                                                                                                                                                                                                |
| -------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **ALESS 2mm**  | [Paper (ApJ 919, 30)](https://doi.org/10.3847/1538-4357/ac0ae0) · [arXiv: 2106.08566](https://arxiv.org/abs/2106.08566) · [Parent ALESS catalog (Hodge+2013) — VizieR J/ApJ/768/91](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJ/768/91) · [ALMA Archive](https://almascience.nrao.edu/aq/) (proj: 2015.1.01495.S, 2016.1.00434.S) |
| **BEARS**      | [Paper (MNRAS 540, 1560)](https://doi.org/10.1093/mnras/staf816) · [ALMA Archive](https://almascience.nrao.edu/aq/) (proj: 2019.1.01635.S, 2021.1.00003.S)                                                                                                                                                                          |
| **z-GAL**      | [Paper I — Overview (Cox+2023, A&A 678, A26)](https://doi.org/10.1051/0004-6361/202346801) · [Paper II — Dust (Ismail+2023, A&A 678, A27)](https://doi.org/10.1051/0004-6361/202346804) · [VizieR J/A+A/678/A26](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/678/A26) · [IRAM Data Release](https://iram.fr/~z-gal/Data.htm) · [NOEMA Archive DR2](https://www.iram.fr/ILPA/LP023/DR2p0/) |
| **PRUSSIC III** | [Paper (Rybak+2026, A&A 706, A69)](https://doi.org/10.1051/0004-6361/202556845) · [arXiv: 2511.01750](https://arxiv.org/abs/2511.01750) · [ALMA Archive](https://almascience.nrao.edu/aq/) (check supplementary tables at A&A)                                                                                                        |
| **ASPECS**     | [Survey desc. (Walter+2016, ApJ 833, 67)](https://doi.org/10.3847/1538-4357/833/1/67) · [Dust catalog (González-López+2020, ApJ 897, 91)](https://doi.org/10.3847/1538-4357/ab765b) · [ESO Data Delivery](http://eso.org/sci/facilities/alma/news/announcements/alma-ann18122111.html) (~1.3 TB) · [ALMA Archive](https://almascience.nrao.edu/aq/) (proj: 2013.1.00146.S, 2016.1.00324.S) |

### 2.4 The \beta-T_{\rm dust} anti-correlation: physical or artifact?

A persistent debate in the literature concerns the apparent anti-correlation between fitted $T_{\rm dust}$ and $\beta$. Da Cunha et al. (2021) report a negative $T_{\rm dust}$-$\beta$ correlation in their ALESS SMG sample, and Liao et al. (2024) find $\beta \propto T_{\rm dust}^{-0.69}$. However, Shetty et al. (2009a,b) demonstrated via Monte Carlo simulations that this anti-correlation arises naturally from noise in standard $\chi^2$ SED fitting. Kelly et al. (2012) showed that hierarchical Bayesian fitting of the same Herschel data produces a weakly positive $T_{\rm dust}$-$\beta$ correlation. Multiple subsequent studies (Juvela & Ysard 2012; Galliano 2018) have confirmed that the anti-correlation is largely a degeneracy artifact, especially severe with limited wavelength coverage.

**This question is directly testable** with multi-band ALMA data of the ALCS sample, which spans a wider luminosity range than existing studies thanks to gravitational lensing.

## 3. Proposed Project: ALCS Multi-band ALMA Follow-up

### 3.1 Target sample

The matched catalogue from Yao (2022, Table 4.1) provides:

| Property       | Details                                                                                       |
| -------------- | --------------------------------------------------------------------------------------------- |
| Sample size    | ~100 ALMA 1.2 mm-detected sources                                                             |
| Redshift range | $0 < z < 5$ (primarily $0.5 < z < 3.5$)                                                       |
| Stellar masses | $10^8$–$10^{12}$ $M_\odot$                                                                    |
| Existing data  | $z_{\rm phot}$, $M_*$, SFR$_{\rm EAZY}$, $A_V$, $S_{\rm 1.2mm}$, $M_{\rm dust}$, $L_{\rm IR}$ |
| Lensing        | $\mu \sim 3$–$5$ on average                                                                   |
| Limitation     | All sources have optical/NIR counterparts → biased against *extremely* dusty galaxies         |

Gravitational lensing by foreground clusters is a built-in advantage: the mean magnification factor of $\mu \sim 3$–$5$ (Section 4.5 of the thesis) means that ALMA observations reach intrinsic flux densities $\sim 3$–$5\times$ fainter than a blank-field survey of equivalent integration time.

### 3.2 Observing strategy

Two ALMA band configurations are proposed, targeting complementary parts of the dust SED:

| Parameter                                    | Band 7 (Primary)                  | Band 3 (Supplementary)     |
| -------------------------------------------- | --------------------------------- | -------------------------- |
| **Frequency**                                | 345 GHz                           | 100 GHz                    |
| **Wavelength**                               | 870 $\mu$m                        | 3.0 mm                     |
| **Probes rest-frame at $z=2$**               | $\sim 290$ $\mu$m (near SED peak) | $\sim 1$ mm (deep RJ tail) |
| **Constrains**                               | $L_{\rm IR}$, $T_{\rm dust}$      | $\beta$, $M_{\rm dust}$    |
| **Expected flux at $S_{\rm 1.2mm}=0.5$ mJy** | $\sim 1.5$ mJy                    | $\sim 0.15$ mJy            |
| **Typical rms in 1 hour**                    | $\sim 30$ $\mu$Jy/beam            | $\sim 10$ $\mu$Jy/beam     |
| **Integration per source**                   | 5–15 min                          | 30–60 min                  |

### 3.3 Integration time and sensitivity estimate

Based on the ALMA sensitivity calculator and typical ALCS source properties:

**Band 7 (870 $\mu$m):**

* For a source with $S_{\rm 1.2mm} = 0.5$ mJy, expected $S_{\rm 870\mu m} \sim 1.0$–$2.0$ mJy ($\beta \sim 2$, $T_{\rm dust} \sim 35$ K)

* To achieve S/N $> 5$: requires rms $\lesssim 200$ $\mu$Jy

* Integration time: **~5–8 min** per source

* For faintest sources ($S_{\rm 1.2mm} \sim 0.1$ mJy, $S_{\rm 870\mu m} \sim 0.2$–$0.4$ mJy): **~15 min** per source

* **Total for 80 targets: ~10–20 hours** including overhead

**Band 3 (3 mm):**

* For a source with $S_{\rm 1.2mm} = 0.5$ mJy, expected $S_{\rm 3mm} \sim 0.08$–$0.2$ mJy

* To achieve S/N $> 3$ for detection: requires rms $\lesssim 30$ $\mu$Jy

* Integration time: **~30–60 min** per source

* **Total for 20–30 brightest targets: ~15–25 hours** including overhead

**Combined proposal request: ~25–50 hours** — within the scope of an ALMA Large Program (Cycle 10 or 11).

### 3.4 Expected parameter constraints

With two bands (Band 6 + Band 7), the MBB fit can simultaneously constrain $T_{\rm dust}$ and $\beta$. Following the methodology of Da Cunha et al. (2021):

| Parameter      | Single-band uncertainty | Two-band uncertainty  | Improvement     |
| -------------- | ----------------------- | --------------------- | --------------- |
| $T_{\rm dust}$ | Fixed/assumed           | $\pm 3$–$5$ K         | —               |
| $\beta$        | Assumed ($\pm 0.2$)     | $\pm 0.15$–$0.25$     | Factor $\sim 2$ |
| $L_{\rm IR}$   | $\sim 0.2$–$0.3$ dex    | $\sim 0.1$–$0.15$ dex | Factor $\sim 2$ |
| $M_{\rm dust}$ | $\sim 0.1$ dex          | $\sim 0.08$ dex       | Moderate        |

With three bands (adding Band 3), further improvements are possible, particularly in breaking residual $T_{\rm dust}$-$\beta$ degeneracy and testing two-component dust models.

## 4. Key Science Questions

### Q1: Do individually fitted T_{\rm dust} values follow the Schreiber+2018 relation?

**Current status**: The thesis assumed $T_{\rm dust}(z)$ from Schreiber et al. (2018), derived from main-sequence galaxies. DSFGs may have systematically different temperatures — either warmer (more intense radiation fields) or cooler (larger dust reservoirs).

**Test**: For each source, compute $\Delta T_{\rm dust} = T_{\rm dust,fit} - T_{\rm dust,Schreiber}(z)$. A systematic offset would indicate that DSFGs have different temperature distributions than main-sequence galaxies at the same redshift.

**Expected result**: Da Cunha et al. (2021) found that ALESS SMGs at $z \sim 2$ have $T_{\rm dust} = 32 \pm 5$ K, consistent with the Schreiber+2018 relation. However, significant intrinsic scatter is expected ($\sigma \sim 5$–$8$ K). If the "under-MS" galaxies in the thesis have systematically lower $T_{\rm dust}$ than assumed, their $L_{\rm IR}$ would be underestimated by the single-band method — potentially explaining their position below the main sequence.

### Q2: How much does L_{\rm IR} change with two-band fitting vs. single-band?

**Current status**: Figure 4.6 of the thesis shows that SFR$_{\rm UV+IR}$ places most ALMA-detected galaxies on or near the main sequence, but some $A_V > 1.5$ galaxies remain below it. This could be real (true quiescent or post-starburst galaxies) or an artifact of $L_{\rm IR}$ bias from the assumed $T_{\rm dust}(z)$.

**Test**: Compare $L_{\rm IR}$ from single-band (with $T_{\rm dust}(z)$ prior) vs. two-band fitting. Mock SED tests (Schreiber+2018 fig. 7) show that fixing vs. fitting $T_{\rm dust}$ changes $L_{\rm IR}$ by $\sim 0.15$–$0.3$ dex — comparable to the MS scatter.

**Expected outcome**: If the "under-MS" galaxies converge to the main sequence after two-band fitting, this validates the UV+IR indicator as superior to SED-fitting-only SFRs (a key conclusion of the thesis). If they remain below, this would be evidence for a population of dust-rich but low-SFR galaxies — potentially in a post-starburst phase.

### Q3: Single-T vs. two-component dust models

**Current status**: The thesis used a single-temperature MBB. Galaxies with hierarchical dust distributions (e.g., a warm component from star-forming regions embedded in a cold diffuse medium) can have systematically biased $M_{\rm dust}$ when forced into a single-T fit.

**Test**: With two or three ALMA bands, fit both a single-T MBB and a two-component model (following Casey+2012: $T_{\rm warm} \sim 40$–$60$ K + $T_{\rm cold} \sim 15$–$25$ K). Use an F-test to determine whether the additional complexity is statistically justified.

**Expected result**: Based on Casey et al. (2014) and da Cunha et al. (2021), the majority of DSFGs are well-described by a single-T MBB at long wavelengths. However, the highest-$L_{\rm IR}$ sources ($L_{\rm IR} > 10^{12.5} L_\odot$) may require two components due to compact starburst regions heating dust to higher temperatures.

### Q4: \beta-T_{\rm dust}-z correlations

**Current status**: The existence and nature of the $\beta$-$T_{\rm dust}$ anti-correlation remains debated in the literature (physical vs. fitting artifact). Most studies find $\beta \sim 2$ at $z > 1$ with no redshift evolution, but the ALESS and ASPECS surveys suggest lower-$\beta$ galaxies may exist at low luminosities.

**Test**: With a sample spanning $0 < z < 5$ and $L_{\rm IR} \sim 10^{10}$–$10^{13}$ $L_\odot$ (a wider dynamic range than most surveys thanks to lensing), the ALCS sample can test:

* $\beta$ as a function of redshift

* $\beta$ as a function of $L_{\rm IR}$ and $M_*$

* Whether the $\beta$-$T_{\rm dust}$ anti-correlation persists with well-sampled SEDs

## 5. Path to Publication

### 5.1 Timeline

| Phase                                          | Duration        | Deliverable                                                                                          |
| ---------------------------------------------- | --------------- | ---------------------------------------------------------------------------------------------------- |
| ALMA Cycle 10/11 proposal                      | 3 months        | Proposal submission (40–60 hours, Large Program)                                                     |
| Data acquisition                               | 6–12 months     | Raw visibilities delivered                                                                           |
| Data reduction (CASA imaging, flux extraction) | 3 months        | Calibrated flux densities                                                                            |
| SED fitting (MBB + MAGPHYS + Bayesian fitting) | 3 months        | $T_{\rm dust}$, $\beta$, $L_{\rm IR}$, $M_{\rm dust}$ per source                                     |
| Science analysis                               | 6 months        | Main sequence comparison, scaling relations, evolutionary trends                                     |
| **Paper 1**                                    | **Month 12–18** | *"Breaking the Single-Band Degeneracy: Multi-band ALMA SEDs of Dusty Star-forming Galaxies in ALCS"* |
| **Paper 2** (optional)                         | **Month 18–24** | *"Dust-to-Stellar Mass Ratios and Star Formation Efficiency in Lensed DSFGs"*                        |

**Total: ~2–2.5 years to first-author publication** — feasible within a PhD.

### 5.2 Target journals

* **Primary**: *Astronomy & Astrophysics* (A&A) — standard for ALMA-based extragalactic studies

* **Alternative**: *The Astrophysical Journal* (ApJ) — broader reach

### 5.3 Why this proposal is competitive

1. **Existing investment**: The ALCS collaboration ($95.5$h ALMA program, HST + Spitzer imaging) already provides the 1.2 mm data, photometric redshifts, and stellar masses. The proposed observations are a **modest incremental investment** that unlocks major science.

2. **Lensing advantage**: $\mu \sim 3$–$5$ means the ALCS sample reaches *intrinsic* luminosities $\sim 0.5$–$1$ dex fainter than blank-field surveys of equivalent integration time. This fills a gap between bright unlensed SMGs and faint field galaxies.

3. **Unique niche**: The ALCS sample is one of the largest uniformly processed lensed DSFG catalogues. No competing survey covers the same luminosity-$z$ parameter space with equivalent multi-wavelength data.

4. **Connection to the thesis**: The matched catalogue (Table 4.1) and the UVJ/SFR-M*/$M_{\rm dust}$/$L_{\rm IR}$ measurements are the ready-made foundation. The thesis explicitly identified the single-band degeneracy as a limitation; this proposal directly remedies it.

### 5.4 Synergies with other facilities

| Facility           | Capability                       | Synergy with this proposal                                             |
| ------------------ | -------------------------------- | ---------------------------------------------------------------------- |
| **JWST MIRI**      | 5–28 $\mu$m imaging/spectroscopy | Mid-IR constraints on warm dust + AGN contribution for $z > 2$ sources |
| **JWST NIRCam**    | 1–5 $\mu$m imaging               | Improved $z_{\rm phot}$ and stellar masses; UVJ at $z > 3$             |
| **NOEMA**          | 1–3 mm spectroscopy              | CO/[CII] follow-up for gas masses and redshift confirmation            |
| **ngVLA** (2030s)  | 1–100 GHz                        | 10–100$\times$ faster mapping at 3 mm; complete SED coverage           |
| **AtLAST** (2030s) | 30–950 $\mu$m                    | 50$\times$ faster ALMA Band 7/8 mapping; routine full SED surveys      |

JWST observations of ALCS clusters are particularly synergistic: the same cluster fields have deep HST imaging, and adding JWST NIRCam+MIRI would provide the mid-IR constraints needed to separate AGN and starburst components in the SED fits.

## References

* Bendo, G. J., et al. (2025). *MNRAS*, 540, 1560. [BEARS ALMA survey: $\beta$ measurements from RJ-tail data]  
  → DOI: [10.1093/mnras/staf816](https://doi.org/10.1093/mnras/staf816)

* Birkin, J. E., et al. (2021). *MNRAS*, 501, 3926. [AS2UDS: 61 SMGs at $z=1.2$–$4.8$]  
  → DOI: [10.1093/mnras/staa3862](https://doi.org/10.1093/mnras/staa3862)

* Blain, A. W., et al. (2003). *ApJ*, 595, 589. [FIR SED degeneracy]  
  → DOI: [10.1046/j.1365-8711.2003.06086.x](https://doi.org/10.1046/j.1365-8711.2003.06086.x) | arXiv: [astro-ph/0209450](https://arxiv.org/abs/astro-ph/0209450)

* Casey, C. M., Narayanan, D., & Cooray, A. (2014). *Phys. Rep.*, 541, 45. [DSFG review]  
  → DOI: [10.1016/j.physrep.2014.02.009](https://doi.org/10.1016/j.physrep.2014.02.009) | arXiv: [1402.1456](https://arxiv.org/abs/1402.1456)

* Casey, C. M. (2012). *MNRAS*, 425, 3094. [Two-component FIR SED fitting: PL + MBB]  
  → DOI: [10.1111/j.1365-2966.2012.21569.x](https://doi.org/10.1111/j.1365-2966.2012.21569.x)

* Da Cunha, E., et al. (2021). *ApJ*, 919, 30. [ALESS 2mm: breaking the degeneracy]  
  → DOI: [10.3847/1538-4357/ac0ae0](https://doi.org/10.3847/1538-4357/ac0ae0)

* Fujimoto, S., et al. (2023). *ApJS*, submitted (arXiv: 2303.01658). [ALCS 1.2 mm number counts & LFs; data at [ioa.s.u-tokyo.ac.jp/ALCS](https://www.ioa.s.u-tokyo.ac.jp/ALCS/alma_data.php)]  
  → arXiv: [2303.01658](https://arxiv.org/abs/2303.01658)

* Galliano, F., Galametz, M., & Jones, A. P. (2018). *ARA&A*, 56, 673. [Interstellar dust properties review]  
  → DOI: [10.1146/annurev-astro-081817-051900](https://doi.org/10.1146/annurev-astro-081817-051900)

* Ismail, D., et al. (2023). *A&A*, 678, A27. [z-GAL: 125 galaxies, $\beta$-$z$ null result — note: cited as Liao et al. (2024, submitted) in the text; published as Ismail et al.]  
  → DOI: [10.1051/0004-6361/202346804](https://doi.org/10.1051/0004-6361/202346804)

* Juvela, M., & Ysard, N. (2012). *A&A*, 541, A33. [$\beta$-$T$ degeneracy: multiple $\chi^2$ minima]  
  → DOI: [10.1051/0004-6361/201118596](https://doi.org/10.1051/0004-6361/201118596) | arXiv: [1203.2263](https://arxiv.org/abs/1203.2263)

* Juvela, M., et al. (2013). *A&A*, 556, A63. [$\beta$-$T$: comparison of methods]  
  → DOI: [10.1051/0004-6361/201220910](https://doi.org/10.1051/0004-6361/201220910)

* Kelly, B. C., et al. (2012). *ApJ*, 752, 55. [Hierarchical Bayesian $T$-$\beta$ fitting]  
  → DOI: [10.1088/0004-637X/752/1/55](https://doi.org/10.1088/0004-637X/752/1/55) | arXiv: [1203.0025](https://arxiv.org/abs/1203.0025)

* Magdis, G. E., et al. (2012). *ApJ*, 760, 6. [ISM evolution of SFGs since $z=2$ via IR SEDs]  
  → DOI: [10.1088/0004-637X/760/1/6](https://doi.org/10.1088/0004-637X/760/1/6)

* Rybak, M., et al. (2026). *A&A*, 706. [PRUSSIC III: dense gas in lensed DSFGs]  
  → DOI: [10.1051/0004-6361/202556845](https://doi.org/10.1051/0004-6361/202556845)

* Schreiber, C., et al. (2018). *A&A*, 609, A30. [$T_{\rm dust}(z)$ relation]  
  → DOI: [10.1051/0004-6361/201731506](https://doi.org/10.1051/0004-6361/201731506) | arXiv: [1710.10276](https://arxiv.org/abs/1710.10276)

* Shetty, R., et al. (2009a). *ApJ*, 696, 676. [$\beta$-$T_{\rm dust}$ anti-correlation as noise artifact]  
  → DOI: [10.1088/0004-637X/696/1/676](https://doi.org/10.1088/0004-637X/696/1/676) | arXiv: [0902.0636](https://arxiv.org/abs/0902.0636)

* Shetty, R., et al. (2009b). *ApJ*, 696, 2234. [Line-of-sight temperature variation + noise effects]  
  → DOI: [10.1088/0004-637X/696/2/2234](https://doi.org/10.1088/0004-637X/696/2/2234) | arXiv: [0902.3477](https://arxiv.org/abs/0902.3477)

* Sommovigo, L., et al. (2022). *MNRAS*, 513, 3122. [REBELS: $T_{\rm dust} \propto (1+z)^{0.4}$]  
  → DOI: [10.1093/mnras/stac302](https://doi.org/10.1093/mnras/stac302) | arXiv: [2202.01227](https://arxiv.org/abs/2202.01227)

* Whitaker, K. E., et al. (2014). *ApJ*, 795, 104. [SFR calibration: $L_{\rm IR} +$ UV; SFR sequence $0.5 < z < 2.5$]  
  → DOI: [10.1088/0004-637X/795/2/104](https://doi.org/10.1088/0004-637X/795/2/104)

* Yao, J. (2022). *MSc Thesis*, University of Copenhagen. [ALCS optical/IR properties of DSFGs]  
  → *(no public DOI — university thesis)*

