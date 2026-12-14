# Diet, energy intake and body size in levothyroxine-treated US adults (NHANES 2007–2012)

**Status: preliminary analysis.** Not peer reviewed. See *Limitations* before citing.

Author: Alae-Eddine Abbassi, clinical research associate and epidemiologist (DU Méthodes Statistiques en Santé, ISPED Bordeaux)

![Body size, energy intake and diet composition in levothyroxine users vs untreated adults](figure_diet.png)

**Figure.** Adjusted percent difference in mean between adults on levothyroxine (n = 957) and adults on no thyroid hormone (n = 13,853). (a) Energy intake and body size. (b) Nutrient intakes expressed per 1,000 kcal. Adjusted for age, age², sex, race/ethnicity, income, survey cycle and weekend recall. Filled markers: false discovery rate q < 0.05 across the 20 outcomes. Bars: 95 % confidence intervals.

## Question

People treated for hypothyroidism often report weight gain and difficulty losing weight despite a normal TSH. In NHANES 2001–2012, levothyroxine users had a higher BMI while reporting fewer calories per kg of body weight (Peterson, McAninch & Bianco, *J Clin Endocrinol Metab* 2016, [doi:10.1210/jc.2016-2660](https://doi.org/10.1210/jc.2016-2660)). This analysis asks two questions with a full nutritional-epidemiology approach:

1. Is the excess body weight of levothyroxine users explained by eating more?
2. Does their **diet composition** differ, including nutrients relevant to thyroid function or levothyroxine absorption (selenium, zinc, iron, calcium, fibre, caffeine)?

## Key findings

1. **Heavier, without eating more.** After adjustment, levothyroxine users had a **4.4 % higher BMI** (95 % CI 2.2–6.5), a 2.4 % larger waist (0.8–4.0) and higher odds of obesity (OR 1.34, 1.11–1.62). Their reported energy intake was **not higher** (−2.6 %, −5.8 to +0.7), and was 6.5 % lower per kg of body weight (−9.9 to −3.0).
2. **Same diet composition.** None of 16 nutrient densities differed after correction for multiple testing. Macronutrients, fibre, calcium, iron, selenium, zinc, sodium and vitamin D were within ±2 % of controls.
3. **Caffeine** was the only nutrient with a nominal difference: about 10 % lower per 1,000 kcal in levothyroxine users (−18.7 to −0.1; q = 0.24). This was stronger in women and in those with a normal TSH, but did not survive correction.
4. **Robust** to the exclusion of controls reporting a thyroid problem and to restriction to women. In the smaller thyroid subsample with a normal TSH, the BMI difference was similar (+4.8 %, 1.2–8.5), with wider intervals.

**Interpretation.** The excess body weight of levothyroxine-treated adults does not come with higher reported energy intake or a different diet. This replicates Peterson et al. on a larger, diet-focused sample and points towards differences in energy expenditure or metabolism, rather than diet, as an explanation worth testing. The lower energy intake per kg is partly arithmetic (same intake divided by a higher weight) and should not be read on its own.

## Data

Public NHANES files (CDC/NCHS), cycles 2007–2008 (E), 2009–2010 (F), 2011–2012 (G). Not redistributed. Download into `data/`:

| Component | Files |
|---|---|
| Demographics | DEMO_E, DEMO_F, DEMO_G |
| Dietary interview, total nutrients, day 1 | DR1TOT_E, DR1TOT_F, DR1TOT_G |
| Body measures | BMX_E, BMX_F, BMX_G |
| Prescription medications | RXQ_RX_E, RXQ_RX_F, RXQ_RX_G |
| Medical conditions | MCQ_E, MCQ_F, MCQ_G |
| Thyroid profile (sensitivity analysis) | THYROD_E, THYROD_F, THYROD_G |

URL pattern: `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<start year>/DataFiles/<FILE>.xpt`

## Methods

**Sample (see `results/flow.csv`).** 29,353 participants with a day-1 dietary record → aged 20+ (17,085) → reliable recall and positive dietary weight (15,983) → not pregnant (15,811) → no liothyronine, desiccated or unspecified thyroid preparation (15,775) → plausible energy intake, 500–3,500 kcal/day for women and 800–4,200 for men (Willett) → **14,810 adults, 957 on levothyroxine**.

**Exposure.** Levothyroxine reported in the 30-day prescription medication interview. Comparators: no thyroid hormone. Unlike thyroid-profile analyses, this uses the full examined sample, which gives about twice as many treated participants.

**Outcomes.** Energy intake (kcal/day and kcal/kg), BMI, waist circumference, obesity (BMI ≥ 30), and 16 nutrients from the first 24-hour recall expressed as density per 1,000 kcal (nutrient density method, to separate diet composition from amount eaten).

**Models.** Survey-weighted log-link regression (quasi-Poisson with robust variance), giving the adjusted percent difference in mean; logistic regression for obesity. Covariates: age, age², sex, race/ethnicity, income-to-poverty ratio, cycle, weekend recall (Friday to Sunday). Day-1 dietary weights (WTDRD1) divided by 3. Cluster-robust standard errors by stratum × PSU. Benjamini–Hochberg false discovery rate over the 20 outcomes within each sample.

**Sensitivity analyses.** (B) controls reporting a thyroid problem excluded; (C) women only; (D) thyroid subsample with TSH 0.34–5.6 mIU/L.

## Outputs

| File | Content |
|---|---|
| `results/flow.csv` | Participant flow |
| `results/table1_characteristics.csv` | Characteristics by group |
| `results/table2_diet_body.csv` | All outcomes, four samples: weighted means, adjusted % difference, CI, p, q |
| `results/table3_obesity.csv` | Odds ratio of obesity, four samples |

## Limitations

- **One 24-hour recall per person** describes the group's usual intake but not each person's; under-reporting of energy is more common in people with obesity, which could hide a true excess intake.
- **Cross-sectional**: weight gain may precede diagnosis and treatment, and some participants may have been prescribed levothyroxine partly because of weight-related complaints.
- **No iodine or soy intake** in these total-nutrient files, and dietary supplements are not included.
- **No physical activity or energy expenditure data** in this analysis; the energy-expenditure explanation is a hypothesis, not a finding.
- **Variance** approximates the NHANES design by clustering rather than full Taylor linearisation. Sensitivity analysis D combines dietary weights with a thyroid subsample.

## Related repositories

- `nhanes-levothyroxine-phq9`: depressive symptoms in levothyroxine users with normal TSH.
- `nhanes-ft3ft4-symptoms`: FT3/FT4 ratio and symptoms under levothyroxine.
- `meps-levothyroxine-qol`: quality of life in levothyroxine users, MEPS 2021–2023.

## Reproduce

```bash
pip install -r requirements.txt
python analysis.py
python make_figure.py
```

## Licence

Code: MIT. NHANES data are public domain (US CDC / NCHS).
