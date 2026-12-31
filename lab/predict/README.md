# Predictions stored before any playing (2026-12-28)
Computed only. The rule ([RULE.md](RULE.md)) was committed before the results existed (d3cce75). Full table: [table.txt](table.txt), numbers with all three lips: [predictions.json](predictions.json). Programs: pred.py, table.py; air work from ../length/ev.py.

All shapes have the **same cup (1.3 mL, estimated) and throat (3.66 mm)**; only the backbore differs (Frost's 2014 measurements; R1 is ours, throat 3.60, so throat and length differ too). So these are predictions for exchanging the backbore, not for the finished products, whose cups and rims differ. Reference: Bach 10 (from a 7C). Shires and AR Resonance are absent: no dimensions.

Code names: B24 = Bach 5A, B7 = 5B, B76 = 7D, B117 = 7E, G7C = unmarked "7C", SX = Schilke 11AX, SC = Schilke 16C4, SA = Schilke 14A4A, YC = Yamaha 14C4, YA = Yamaha 13A4A, YMG = Yamaha Mark Gould.

## What the model predicts, against Bach 10
| backbore | lighter / quicker | heavier / slower |
|---|---|---|
| Schilke 16C4 | air work: 3rd -6 %, 4th -3 %, 5th -2 %, 6th -10 % | lowest sounding pressure: 5th +6 %, 6th +11 %, 8th +12 %; attack 3rd-6th +5 to +10 %; 8th held over a 40 c narrower range of lip tuning |
| R1 | air work: 3rd -6 %, 4th -2 %, 6th -9 % | lowest sounding pressure: 5th +9 %, 6th +12 %, 8th +9 %; attack 3rd +5 %, 5th +7 %; 8th held over a 40 c narrower range |
| Schilke 14A4A | attack 2nd-8th -3 to -9 %; lowest sounding pressure 5th -6 % | air work: 2nd +7 %, 3rd +11 %, 4th +6 %, 5th +15 %, 6th +17 % |
| Bach 7E | air work: 3rd -5 %, 6th -7 % | 8th needs +8 % pressure; attack with unchanged lip setting 4th-8th +4 to +8 % |
| Yamaha Mark Gould | attack 6th -4 %, 8th -6 % | air work: 3rd +4 %, 4th +3 %, 5th +4 % |

**No clear difference predicted:** Bach 5A, 5B, 7D, unmarked 7C, Schilke 11AX, Yamaha 14C4 and 13A4A: a few single cells, mostly 1-6 % (Bach 5A and Yamaha 14C4: 3rd partial with an unchanged lip setting starts at +24 % pressure).

## Would refute the model
- 16C4 and 14A4A backbores on the same cup: the model says 14A4A speaks quicker but takes more air, 16C4 the opposite. If a repeatable blind comparison gives the reverse, or no difference, the model fails for that item.
- If the seven backbores above differ clearly and repeatably, the model lacks what matters.

## Limits
- Rows as predicted by the rule. Noted afterwards, not used to change it: pressure is stepped by 50 Pa and lip tuning by 20 c, and the null is often exactly 0 there. Hence `hold` cells of 20 c (one step) and all `fail` cells (1-3 points of 100) are at the limit of resolution and should not be tested.
- The null copies gave no false alarm (0 of 252 cells), but the null has only six copies, all of one shape.
- A few notes have no value: the 8th with unchanged lip setting (SA, YA, YMG, lip B), the 2nd (SC, R1). In the air work 3-15 of 108 conditions per shape are missing (Bach 10: 6, Schilke 16C4: 15, R1: 12); means use the rest.
- Lip models B, A, H are one family. Mouth shape as when drinking, lip contact and swelling are not represented.
- Items a player can report (ease, response) are not equal to these numbers; mouth pressure and flow cannot be read from a recording.
