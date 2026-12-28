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
