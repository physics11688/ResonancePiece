# Why every shape ended as a trade-off, and what is not bound by it (2026-12-28)
The owner's question: a copy or a slightly better version has no meaning; why is it so, and is there another option? Computed only. Scripts keep the paths of the working machine.

## 1. A mouthpiece has only about two numbers (few.py)
37 shapes (11 commercial backbores, R1, 25 of ours), three lips. Cup volume and inertance (integral of dz/area) alone predict the left-out shapes: air work R2 0.70-0.78, attack 0.75-0.80; with the order of the two and the total volume 0.77-0.90 and 0.91-0.94. The mouthpiece (9 cm) is short against the wavelength of the strong harmonics (74 cm at 466 Hz), so the lips do not see details of the bore.
Exponents (lips B / A / H, regression with the order of the two as third number): air work ~ volume^(0.8 / 0.7 / 0.7) x inertance^(0.4 / 0.3 / 0.2); attack time ~ inertance^-(0.3 / 0.4 / 0.5), hardly volume. More inertance (tighter): quicker attack, more air. Smaller cup: less air. The rest is pitch and tone. The shapes vary little (sd 5 %), many come from the same searches: valid for this range.

## 2. Where the breath goes (budget.py; lip B, 97 dB at 1 m, Bach 10)
| note (fingering, partial) | lost at the lips | mouthpiece walls | trumpet | radiated |
|---|---|---|---|---|
| 0, 2 | 5 % | 7 % | 82 % | 5 % |
| 0, 4 | 46 % | 9 % | 31 % | 13 % |
| 0, 6 | 66 % | 5 % | 14 % | 15 % |
| 0, 8 | 80 % | 4 % | 8 % | 9 % |

The walls of the mouthpiece take 4-10 % on all nine notes: even a loss-free mouthpiece could save little by that route. Low notes lose their energy in the trumpet, high notes in the jet between the lips. The mouthpiece acts on the second only through the pressure it gives back to the lips (z1: 8th 23.5 % into the mouthpiece instead of 19.9 %).

## 3. The lips are the larger lever, and without the trade-off (lipcmp.py; Bach 10 for all)
| change of the lip model | attack | lowest sounding pressure | air work | lip tuning that holds the note |
|---|---|---|---|---|
| vibrating mass per area x0.8 | -6 % | -15 % | -7 % | -15 c |
| damping lower (Q x1.25) | -4 % | -9 % | -4 % | -13 c |
| rest opening x0.8 | -2 % | -13 % | -3 % | -10 c |
| vibrating mass per area x1.25 | +8 % | +22 % | +10 % | +15 c |
| damping higher (Q x0.8) | +9 % | +16 % | +7 % | +7 c |
| rest opening x1.25 | +4 % | +17 % | +3 % | +2 c |

Attack, starting pressure and air improve together; no bore shape did that. The price is a narrower hold. Whether, and how much, a rim or cup edge changes these lip numbers is not computed and not known here: our model takes the lip as given. All searches so far kept it fixed and so could not find this.

## Consequence
More bore search under the same assumptions will not give a new kind of mouthpiece. Ways out break one assumption each: (a) the lip is given: design how the piece holds the lip; (b) the trumpet is given: mouthpiece and leadpipe as one part; (c) a plain tube: side chambers, tried, cost 7-20 % air.

## 4. The moving area of the lips: a term our searches left out (ap.py)

**The table below is for a one-mode lip and does not hold for the lip used elsewhere: see section 5.**
**Correction to section 3.** "Vibrating mass" there is mass per area. A rim or step that narrows the vibrating part takes away mass and area together, so this number need not change. The proposal "support the lip, so it gets lighter" does not follow from section 3.

Literature read:
- [Artificial player and lumped models, 2026, hal-05715836](https://hal.science/hal-05715836): besides the jet, the lip surface pushes air into the cup (area S). Leaving this out breaks the energy balance; with it the calculated thresholds are higher and nearer to the measured one (measured ~4 kPa, model ~1 kPa with, ~0.2 kPa without). A rigid ring of 5 mm inner radius between lips and mouthpiece gave: lip 206 -> 530 Hz, S 40 -> 8.4 mm2, mass per area 0.51 -> 0.60 kg/m2, damping ratio 0.19 -> 0.09. The lip material differed too, so the changes are not due to the ring alone. Artificial lips, not a playing test.
- [Strauss, arXiv 2404.05056](https://arxiv.org/abs/2404.05056): lips as half plates held by the rim; a narrower vibrating part reaches the same pitch with less muscle. Players already narrow it themselves with the upstream/downstream embouchure, and then the rim is no longer the boundary. Quotes Q 0.46-1.8 for flesh, 3-10 for artificial lips.
- [Open areas of vibrating lips, hal-00474644](https://hal.science/hal-00474644): the rim probably limits the opening width on low loud notes (trombone).
- Rim thickness, 1-DOF paper of 2026 (scriptaintelektual, read only as a search summary): assumes that mass follows rim thickness; no evidence.

Our solver was run with S = 0, and its fast mode ignores S. Threshold of a one-mode outward-striking lip, solved directly (Bach 10, open, partials 2-6, 8; Q 5.6, 0.60 kg/m2 as in the experiment with the ring; rest opening 0.1 mm), Pa:

| | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|
| S = 0 | 60 | 159 | 243 | 366 | 369 | 494 |
| S = 0, width x0.8 | 60 | 161 | 242 | 363 | 362 | 505 |
| S 20 mm2 | 184 | 673 | 825 | 1334 | 1265 | 1123 |
| S 20 mm2, width x0.8 (S x0.64) | 136 | 425 | 575 | 872 | 870 | 929 |
| S 40 mm2 | 906 | none | none | none | none | 2298 |
| S 40 mm2, width x0.8 | 311 | 1483 | 1491 | 2556 | 2051 | 1611 |

- With the term, a width 20 % narrower lowers the threshold by 17-37 % on every partial (S 20), more for S 40. Without it, by nothing. Bore shapes moved it by up to about 10 % on average over the notes (single notes up to 29 %).
- Reason: the lip surface is a second, yielding wall of the cup. For S 40 its static compliance is about 1.7 times that of a 1.3 mL cup. "none" = no threshold found in the range searched.
- With lower Q (3.8, 2.6) most notes find no threshold once S is on; with 1.8 none even without S. So the one-mode lip is too simple for absolute numbers; the direction is the finding.
- Not known: S of a real player; loudness, low notes and flexibility with a narrower part (less flow is likely to cost there); whether a step inside the rim narrows the vibrating part. Simply a smaller rim does it and exists; a lip restrictor is patented (US5353673, title only seen).
- All rankings of bores in this repository were made with S = 0 and need checking with it.

## 5. The moving area in the player's model (correction of section 4)
`solver` now has the swept flow in the fast (modal) player, reciprocal to the pressure drive of both lip modes, and an optional 8th lip number, the opening width. With S = 0 its output is byte-identical to before; a test checks that the coupling makes no energy; onset in the time domain agrees with the direct threshold calculation (about 1.1-1.4 times it, short notes).

**Withdrawn:** "width x0.8 lowers the threshold by 17-37 %". That was a one-mode lip. With the two-mode lip used everywhere else, narrowing width and area together gives -1..-4 % (attack, threshold), air work -2..-8 %: the smaller area helps, the smaller opening costs the same again.

Measured background: [Boutin et al., ICSV26 2019](https://www.phys.unsw.edu.au/jw/reprints/ICSV-Boutin-final.pdf), trombone, one player analysed: the lips sweep forward before they open; effective sweeping width 13-16 mm in a 23 mm rim; this sweep is also what feeds energy to the lips. So S is real and not simply a loss (the model has both sides of it).

**Do the bore rankings survive? (rank.py, 17 bores)** Air work: yes (rank correlation 0.99 at S 20, 0.94 at S 40 mm2). Attack: mostly (0.82, 0.76). Threshold: weakly (0.60, 0.58), hold: no (differences were within noise). z1 and v1: air work -5 -> -8..-10 %, but their small attack gain (-1.5 %) is gone.

## 6. Support above and below the opening (plate.py, sup.py, loud.py)

**A real, soft contact does not deliver this: see `lab/ledge`. The table holds for a perfect hold only.**
One lip as an elastic half plate (a stretched membrane gives the same picture), held by a rim of 16.5 mm inner diameter, free along the opening:

| | S | opening width | mass per area | pitch at the same tissue |
|---|---|---|---|---|
| round rim 14.5 mm | x0.77 | x0.88 | x1.00 | x1.14-1.29 |
| support 5 mm above and below the opening | x0.69 | x1.03 | x1.00 | x1.27-1.53 |
| supports 5 mm left and right | x0.68 | x0.61 | x0.98 | x1.3-2.0 |

S for two lips comes out at 50-90 mm2, the same order as the 40 mm2 of the artificial lips. Support above and below separates area from width; a round rim cannot.

Played (Bach 10 bore, S 40 mm2, same notes, same lip pitch, against no support; %):

| | attack | lowest pressure | air work | hold, cents |
|---|---|---|---|---|
| support 6 mm | -6 | -7 | -9 | +10 |
| **support 5 mm** | **-10** | **-17** | **-15** | **+20** |
| support 4 mm | -13 | -19 | -20 | +18 |
| round rim 14.5 mm | -2 | -4 | -4 | +10 |
| support 5 mm, lip H / lip A | -12 / -12 | -11 / -11 | -17 / -13 | +15 / +30 |

Every partial (2-6, 8) improves on the averages for attack and air work, open and 1-2. Loudest level at equal pressure: -0.5..+2.5 dB. For lip A four held-note entries have no value.

Limits:
- Gain scales with S, which nobody has measured for a trumpet player. At S 20 mm2 a 36 % smaller area gives attack -6, threshold -3, air work -6 %.
- The support is ideal: it holds the lip completely and costs nothing. A real ledge touches soft tissue: extra damping, slipping and discomfort are not in the model. Players may also already do this with their own muscles (Strauss).
- **Cost:** at the same lip tension the pitch is 1.3-1.5 times higher, so low notes need a slacker lip. Partial 2 plays in the model because the lip is free to be tuned; whether a real lip gets that slack is not answered.
- The ledge's effect on the cup bore is not in yet.
- Prior art: US5353673 (Lynch, 1994), a bulge inside the cup against the LOWER lip, claims easier playing and high register; abstract and drawing read, no measurement seen. Support for both lips: not searched thoroughly.
