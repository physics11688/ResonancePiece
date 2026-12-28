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
