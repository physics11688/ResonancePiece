# Mouthpiece lab: mouthpieces for an ordinary trumpet

Everything here is **computed** (1D transmission line, modal lip model). Nothing built, nothing measured. "Ordinary trumpet" = digitised 6335 bore (`refT2`),
an approximation. "Plain" = the generic mouthpiece in `../cad/geom.py`, not a scan of any product. Prior art not searched.

| file | use |
|---|---|
| lab.py, scan.py | mouthpiece + horn model with side branches; scan of tuned resonators |
| mopt.py | optimiser (`mopt.py NAME key=val`) |
| ptest.py | 42-note playing test, against plain; note-by-note limits R +10 %, threshold +15 % or 50 Pa, attack +15 %, slot width -20 % |
| rob.py | same mouthpiece on other horns |
| fit.py, figure.py | quality of the modal fit; picture |

## Results (lip B / A / H)
| | open 8th (plain -47 c) | notes failing of 42 | R by partial 2,3,4,5,6,8 (lip B) | level |
|---|---|---|---|---|
| tuned resonator E2 | -12 | 18 / - / - | 1.00 1.00 0.83 0.83 1.17 1.32 | -1.1 dB |
| B3 shape, deeper cup | -18 | 3 / - / - | 0.90 0.84 0.84 0.76 0.74 0.93 | +1.1 |
| B4d (3.2 mm throat) + damped chamber | about -26 | 1 / 8 / 9 | 0.80 0.78 0.81 0.81 0.92 1.00 | +0.4 |
| **F2 bulged backbore** | **-27** | **1 / 5 / 10** | 0.93 0.90 0.90 0.88 0.99 1.00 | +0.9 |
| F2d = F2 + damped chamber | about -27 | 0 / 11 / 9 | 0.79 0.76 0.79 0.83 0.95 1.00 | +0.4 |

- Tuned resonators raise the 8th but make many notes heavier: dropped.
- F2 keeps the plain cup and throat. Only the backbore changes: 8.4 mm at 47 mm, waist 6.9 mm at 59 mm, 6 mm longer.
- Weak point: attack of the 6th and 8th. Open 8th: 32->36 ms (B), 34->44 (A), 55->72 (H). Most failures are this.
- Horn dependent (rob.py): with half the misfit the 8th goes -23 -> -4 c, but on horns already in tune it goes 15-27 c sharp.
- Flow separation at throat, bulge and waist is not in the model; throats narrower than plain are therefore not allowed in the F series.
  B3, B4, B4d and F2d have not been checked in 3D; nor has F2.
- E1, E3, A4, A5, D2: some tests used a poor modal fit (`fit.py` z > 0.05); do not quote A4, A5, D2 playing numbers.
- `play.py` now keeps residues with negative real part when cutting them spoils the fit. refT2 and V4a unchanged; N7 changed in the open fingering only,
  retested with three lips: still 0/0/0 failing notes. Other N7 numbers in the freeform README predate this.

## Attack of the high notes solved: N2 (same status: computed only)
- The attack follows the **residue** of the note's own resonance (peak height x width), not the peak height. F2 kept the height of the 8th but lost 11 % residue
  (6th: 23 %). `mopt.py` now takes the residue as a target (pr, tol, t8), a fine backbore (fine=1), a throat never narrower than plain, a limit on the
  tuning-slide shift (sh) and the damped chamber together with the shape (kind=damp).
- **N2**: plain cup and throat; 3.7 mm bore kept to 34 mm, bulge 9.8 mm at 60 mm, waist 6.0 mm at 80 mm, 91 mm long; chamber 3 mL at 54 mm behind 3.5e7 Pa s/m3.

| lip B / A / H | F2 | N2 |
|---|---|---|
| failing notes of 42 | 1 / 5 / 10 | **0 / 0 / 1** (123, 8th: threshold +18 %) |
| attack of the 8th, mean ratio | 1.07 / 1.18 / 1.27 | **1.00 / 1.00 / 0.98** |
| open F4 resistance | 0.94 / 0.87 / 0.86 | **0.73 / 0.67 / 0.69** |
| open 8th pitch (plain -47 c) | -27 | -30 |
| level | +0.9 / +0.9 / +1.0 dB | **-1.3 / -1.0 / -1.3 dB** |

- Price: about 1 dB quieter; whole instrument 29 c flatter than with the plain mouthpiece (slide must go in, very roughly 12 mm); still horn dependent
  (8th +12 to +20 c on horns already in tune).
- Not in the model: pressure lost by flow separation in the bulge. Upper bound = kinetic pressure in the throat: a few % of the mouth pressure at F4,
  around 15 % at the high B-flat.
- N4 (shallower cup) is similar but its modal fit is 6-8 %; G4 stronger damping, -2.7 dB. The present protomp chamber (film B) is not matched to N2.

## Can the attack beat the plain mouthpiece? R1, R2 (computed only)
Residue asked to be 1-2 dB ABOVE plain (`tol=-1`, `-2`).

| lip B / A / H | N2 | R1 (plain cup) | R2 (shallower cup) |
|---|---|---|---|
| failing notes | 0 / 0 / 1 | 1 / 1 / 0 (open 6th R +11 %) | 6 / 5 / 5 |
| attack, open 8th (plain 32 / 34 / 55 ms) | 31 / 34 / 52 | 30 / 32 / 46 | 30 / 32 / 46 |
| attack, mean of 42 notes | - | -3 / -3 / -4 % | about -5 to -7 % |
| open 8th pitch (plain -47 c) | -30 | -38 | -39 |
| level | -1.3 / -1.0 / -1.3 | -1.7 / -1.4 / -1.8 dB | -1.6 / -1.2 / -1.6 dB |

The gain is small except for the open 8th with lip H (-16 %). Without the chamber (R4) residue also rises, but the peaks rise too (heavier); not play-tested.
Attack = growth of the tone at constant mouth pressure; tonguing is not modelled.

## Adopted: N2, prototype set in proto_N2/ (never built)
Chosen over R1 (faster attack, but pitch and level worse, open 6th heavier). CAD from `../cad` with `MP=N2`; `asbuilt.py` tests the real geometry:
chamber at the joint (60 mm), 0.1 mm slit film of 103 deg incl. its inertance. Failing notes 0 / 1 / 0 (B / A / H), open F4 R 0.70 / 0.65 / 0.67, open 8th -32 c,
level -1.2 / -0.9 / -1.2 dB. Blank film: 4 failing (lip B). Film 0.08 mm behaves like A, 0.12 mm like C. Modal fit 5.2 % on two fingerings (13, 123).

## N3: shorter and smaller (proto_N3/, never built)
- 85 mm long (N2 91), chamber 2 mL (3), flange 34 mm (38), widening behind the throat at most about 9 deg half angle (N2 about 14; less risk of flow separation).
- **Better impedance fit:** a damped chamber also has non-oscillating decays that the modal model lacked. `play.modes` now allows them (positive weights only) when the fit
  error exceeds 5 %; low-frequency error of the chamber mouthpieces 10 % -> 2 %, remaining error up to 6.5 % overall. N2 was retested the same way; the
  older numbers above (R1, R2, S*, G*, M*, N4 and first N2) predate this and are a little optimistic for the open 6th and the level.

| as built, film B, lip B / A / H | N2 | N3 |
|---|---|---|
| failing notes of 42 | 0 / 2 / 0 | 1 / 1 / 1 |
| largest R ratio, open notes | 1.04 / 1.17 / 0.99 | 1.03 / 1.12 / 1.01 |
| open F4 R | 0.71 / 0.69 / 0.70 | 0.74 / 0.73 / 0.74 |
| level | -1.6 / -1.1 / -1.5 dB | -1.3 / -1.0 / -1.3 dB |
| open 8th (plain -47 c) | -32 | -34 |
| whole instrument vs plain | -27 c (slide 12 mm) | -17 c (slide 7 mm) |

N3.json = U4.json. T3 (first N3) and U2 were heavier at the open 6th (+21 %). rob.py: 8th +9 to +19 c on horns already in tune.

- **proto_N3_twist/**: same acoustics, closed by a ring nut instead of three bolts (`cad/screw.py`, `render_screw.py`, MP=N3). Two pins keep the rear and the film from turning. CAD: no overlap, 0.2 mm thread clearance. Thread strength and sealing not checked.

- **proto_N3_2part/**: film-free, two parts that screw directly together (`cad/twist2.py`, `render_twist2.py`). The gap is a recess 0.15 mm deep, 32 deg wide in the front end face. Playing test vs plain, lips B/A/H: failing 0/3/1, open F4 R 0.72/0.67/0.71, worst attack 1.00/1.06/1.05, level -1.3/-0.9/-1.3 dB. Depth 0.12 to 0.18 mm: linear check only.

- **proto_N3_dial/**: adjustable without parts to swap (`cad/dial.py`, `shutter.py`, `render_dial.py`). Four 90 deg positions put no window or one of three windows (16/24/32 deg equivalent at 0.15 mm) under a notch. Failing notes, lips B/A/H: shut 4/2/3, 1: 0/0/0, 2: 0/1/0, 3: 0/3/1. Twice the standard strength fails 8/14/14 and was dropped. Slimmed from 33 to 27 mm across (chamber follows the bore; same volume and window resistance; thinner walls).

## Correction: realistic 1-1/2C baseline (cup15.py, bach15.json)
The generic cup used so far holds 1.6 mL, too much for a 1-1/2C (estimate 1.3, from a measured Bach 7C of 1.1 cc), and the "plain" backbore differs from the Bach 10 measured by Frost (2014). Against cup estimate + measured Bach 10, 87.3 mm (`BASE=bach15 ptest.py cmp`), N3 with the same new cup (`CUP15=1 asbuilt.py`) fails, lips B/A/H: step 1 1/5/4, step 2 5/10/4, step 3 6/12/5. Open partials 2-4 stay lighter (partial 3 R 0.64-0.80), open partial 6 gets heavier (1.21-1.53). N3 must be re-optimised on this baseline before anything is printed. All earlier comparisons against `plain` carry this caveat.

## N5: re-tuned on the realistic baseline (superseded by N6, proto_N5_dial/)
`mopt.py W0 base=bach15 kind=damp cup=0 fine=1 vd=2 lo=5 wp=2 wr=.5 pr=20 tol=.3 t5=.3 ang=6 wa=3 sh=-6 pos=59 lmax=0 rs=5e7 rmin=4e7 t6=.5 t8=.5` (= N5.json). Heavy notes came from lost residue on partials 6 and 8, now a constraint. Chamber position 49-65 mm hardly matters (W1-W8).
As built (`MP=N5 RS5=8e7|5.5e7|4e7 H=0.15`), failing notes vs bach15, lips B/A/H: step 1 0/1/2, step 2 0/0/3, step 3 0/3/3; open partial 3 R 0.69-0.84; level -0.4 to -1.3 dB; open 8th -44/-41/-37 c (bach15 -51). Cup volume 1.2 or 1.4 mL in both (step 2, lip B): 0 and 1 failing. Not run: shut position, other horns.

## N6: no note heavier than the reference (superseded by N8, ../design/N6/)
User requirement: added resistance is not acceptable on any note. N5 had single notes up to +21 % (partials 6, 8). Opening the throat to 4.2 mm (radius 2.1 to z=22, fading out at 45) and narrower windows (`MP=N6`, RS5 1.6e8/1.2e8/8e7) removes them: `whole.py bach15_t21 N5pB_h150_shut21 N6pB_h150_s1 N5pB_h150_r12t21 N5pB_h150_s1t21` = reference bored out, steps 0-3. No note above +5 % on the mean of three lips.
Scatter: a 0.2 % bore change of the reference moves one note by 12 % (`quick.py bach15_n1 bach15_n2`), so single-note differences near 10 % are not resolved. RS5 5.5e7 with the 4.2 mm throat still gives single notes up to 1.33 (`quick.py N5pB_h150_t210`): do not make the windows deeper. Endurance and air use are not modelled.

## Air needed at equal loudness (air.py): the chamber costs air
Lower R means more flow at the same pressure, not less air for the same sound. At 85/90/95 dB, lip B, against bach15: N6 step 3 flow x1.18, pressure x1.03, air power x1.21 (35 of 42 notes above +5 %; open F4 flow x1.53, pressure x0.92). Shut: flow x1.01, air power x0.98. Reference bored to 4.2 mm: 0.99 / 0.96. Lips A and H not run. The two aims (light feel, little air) therefore need different designs.

## N7: attack of the 8th restored (superseded by N8; parts only in git history)
Two open points of N6 were re-measured with a finer test (`slot.py`, `runslot.sh`: 300 lip steps instead of 60, attack over one period without the 2 ms steps, column `attack_fine_s`). Scatter from a 0.2 % bore change of the reference: attack 1 %, width of a single note up to 10 %.
- **Slot width** of N6 was mostly the coarse lip grid (one step = about 20 cents): the mean over notes equals the reference; worst notes 0.81-0.86, largely fingering 123, partial 8.
- **Attack** of N6 was real and larger than reported: open 8th, lip H, 1.27 / 1.21 / 1.20 / 1.17 (steps 0-3), mean over fingerings 1.09-1.10. Cause: the throat was bored to 4.2 mm after optimisation, costing 0.6-1.5 dB of residue on the 8th; the bored-out reference does the same (1.18).
- Fix: `mopt.py Y3 base=bach15 kind=damp cup=0 fine=1 vd=2 lo=5 wp=2 wr=.5 pr=20 ang=6 wa=3 sh=-10 pos=59 lmax=0 rs=1e8 rmin=8e7 p0=N5 tol=0 thr=2.2 t5=.5 t6=1 t8=.7` (= N7.json; `thr` is new). X1-X4 (4.0-4.2 mm) also restore the attack but X2 made two notes >5 % heavier at step 3 (open 6th 1.05, 13/8 1.07); Y1, Y2, Y4 are variants.
- Results, lips B/A/H, steps 0-3: no note above +5 % on the mean of three lips; attack of the 8th 0.96-1.01, worst of all notes 1.04. Single notes: R 1.18 at 123/8 lip H step 3; width 0.77 at 1/3 lip B step 3, an isolated point of the reference, 0.97 without it (longest unbroken row of lip settings: 0.87 at worst, step 3; one split row 0.70, 12/2 lip A step 0).
- Price: F4 relief at step 3 falls from about 25 % to 18 %, and the open 8th is back at -50 c (N6 -37, reference -51).
- Cup volume 1.2 / 1.4 mL in both (step 3, partials 3, 4, 6, 8): no note above +5 % on the mean, attack of the 8th at most 1.02. Not run: window deeper than 0.15 mm, other horns.
- Chamber position at equal relief of the open 3rd partial (linear, open horn): at 45-70 mm the 8th keeps its peak and residue; in the cup (4-8 mm) it loses 3 dB of peak and 0.5-0.6 dB of residue; 0.3 mL in the cup cannot give the relief, costs 4 dB on the 8th and 25 c of pitch.

## N8: attack, F4 relief and pitch of the 8th together (superseded by N9, ../design/N8/)
N7 gave up F4 relief and the pitch of the 8th. `mopt.py` got `w8` (weight on the pitch of the 8th); sweep Z1-Z8 over throat (4.0-4.7 mm), chamber volume, length and window strength at 5e7. Screening (partials 3, 4, 6, 8, three lips): Z8 (4.0 mm), Z4 and Z5 (looser walls, longer) have heavier notes (up to +10 % on the lip mean) or a slower 8th; Z1 (4.4 mm) one note at +6 %; Z7 (4.7 mm) none.
- N8.json = Z7: `mopt.py Z7 base=bach15 kind=damp cup=0 fine=1 vd=2 lo=6 wp=2 wr=.2 pr=20 ang=6 wa=3 sh=-10 pos=59 lmax=0 rs=6e7 rmin=5e7 p0=N5 tol=0 t5=.5 t6=1 t8=.7 thr=2.35 w8=6`. Windows RS5 1.3e8 / 9e7 / 6.3e7.
- Step 3, lips B/A/H: open F4 R 0.72/0.72/0.74; every note lighter than the reference on the mean of the partials tested in detail, none above +5 % of 42; attack worst 1.05 of all notes; open 8th -40 c (N6 -37, reference -51); threshold +50 Pa at most.
- Steps 0-2 keep a slower open 8th with lip H only: 1.15 / 1.10 / 1.08.
- Cup 1.2 / 1.4 mL in both (step 3): no note heavier on the lip mean, single worst 1.15, attack of the 8th at most 1.05.
- Air at equal loudness (`air.py`, lip B, steps 0-3): flow x1.02 / 1.12 / 1.16 / 1.21, open F4 x1.05 / 1.39 / 1.47 / 1.67 with pressure x1.01 / 0.91 / 0.92 / 0.88. The chamber costs the air, not the 4.7 mm throat. Lips A and H not run.
- Endurance and flow separation are not modelled. Not run: windows deeper than 0.15 mm, other horns.
- Balance (`balance.py`, usual fingerings, mean of three lips): semitone steps of R are no rougher than the reference (rms 9.3-10.2 % against 10.7 %), but the relief is in the low and middle register only. R of partials 6, 8 over partials 3, 4: reference 0.69, N8 steps 0-3 0.65 / 0.76 / 0.81 / 0.87, N6 step 3 0.87. Step 2 was therefore the recommended everyday setting (now step 1, see the scorecard at the end).

## Less pressure AND less air at equal loudness, no chamber: Q1, Q2 (computed, not adopted)
`airopt.py`: fast air test (fingerings 0 and 12) used directly as the objective; 88 random backbores on the 1.2 mL cup, quadratic fit (leave-one-out rms about 1 %), optimum under limits on residue and pitch, then all 42 notes x 3 lips. Two levers, both small: a wider backbore lowers the pressure, a shallower cup (1.3 -> 1.2 mL) lowers the flow by about 5 % (lip B).

| against bach15, lip B / A / H | Q1 (attack kept) | Q2 (widest useful) |
|---|---|---|
| air at equal loudness | 0.97 / 0.96 / 0.99 | 0.97 / 0.97 / 1.01 |
| mouth pressure | 0.98 / 0.99 / 0.97 | 0.93 / 0.94 / 0.94 |
| open F4 air, pressure | 1.01 / 1.01 / 1.04, 0.95 / 0.95 / 0.89 | 1.06 / 1.06 / 1.11, 0.87 / 0.87 / 0.83 |
| attack of the 8th, mean (worst note) | 0.99 / 1.02 / 1.02 (1.05) | 1.05 / 1.17 / 1.24 (1.33) |
| slot width, partial 4, mean | 0.89 | 0.86 |
| open 8th (reference -51 c) | -51 c | -34 c |

- Without a chamber the attack of the open 8th (lip H) follows its pitch against the 4th, not its residue: +3 c no delay, +6 c 1.11, +10 c 1.16, +14 c 1.21, +24 c 1.33; the shut N7 (-2 c, 0.99) and N8 (+7 c, 1.15) lie on the same line. Better pitch of the 8th and a fast attack are therefore opposed unless the chamber damps the octave below.
- Conclusion: the inner shape of the mouthpiece can save only about 4-6 % of air power with the attack kept. Not worth a part. N8 remains; its dial covers the two kinds of ease separately (shut: air as the reference; steps 1-3: less pressure, more air).

## Which is best balanced? scorecard.py (mean of three lips, against bach15)
| | air | pressure | F4 air / pressure | worst note, air power | registers (1 = as reference) | attack mean / worst, usual fingerings | slot, worst partial | open 8th |
|---|---|---|---|---|---|---|---|---|
| Q1 | 0.97 | 0.98 | 1.02 / 0.93 | 1.02 | 0.98 | 1.01 / 1.04 | 0.89 | +3 c |
| Q2 | 0.98 | 0.93 | 1.07 / 0.86 | 0.99 | 1.00 | 1.07 / 1.33 | 0.86 | +24 c |
| N7 0 / 1 / 2 / 3 | 1.02 / 1.10 / 1.12 / 1.16 | 1.01 / 1.02 / 1.03 / 1.05 | 1.00-1.49 / 1.06-0.94 | 1.12 / 1.24 / 1.29 / 1.42 | 1.01 / 0.94 / 0.91 / 0.87 | 0.99 / 1.03-1.04 | 0.97-1.00 | -2 to +2 c |
| N8 0 / 1 / 2 / 3 | 1.02 / 1.12 / 1.16 / 1.22 | 0.99 / 1.01 / 1.02 / 1.03 | 1.01, 1.35, 1.48, 1.64 / 1.04, 0.95, 0.93, 0.90 | 1.05 / 1.28 / 1.39 / 1.51 | 1.00 / 0.90 / 0.87 / 0.84 | 1.02, 1.02, 1.01, 1.01 / 1.15, 1.10, 1.08, 1.05 | 0.97-0.99 | +7 / +9 / +11 / +14 c |

Nothing beats the reference everywhere. N8 is kept because step 0 is close to the reference on every count and the other steps add relief; step 1 is the everyday setting: most of the F4 relief of step 2 (R -17 % against -21 %) for less air and less tilt. Registers here = air power of partials 6, 8 over 3, 4 at equal loudness.

## Sound: a tune on the computed trumpet (sound.py; lip B, 1 m, every note at 90 dB, against bach15)
N8 step 1 on refT2, spectral centroid by note: open 2/3/4/5/6/8 x1.40/1.19/1.10/1.12/0.99/0.97, 1/3 x1.17, 12/3 x1.21, 13/3 x1.04 (mean x1.12): low and middle register brighter,
high register unchanged. The first three harmonics stay within 2 dB; the change is in the upper ones. A 0.2 % change of the bore gives x1.00, below 0.5 dB. At equal mouth pressure the tune is 0.2 dB louder.
Not in the model: steepening of the wave in the tube (the brass sound of loud playing), room, player. No listening test.

## N9: high register only (N8 relief, attack of the 8th at or below the reference)
The user heard the 8th of N8 as reluctant in the rendered tune: in that sound it reaches half level after 52 ms against 47 ms (90 dB), and partials 6-8 of the note are 9-14 dB weaker.
- Sweep V1-V16 with `mopt.py`, start N8, throat, chamber and windows unchanged, higher `t8` (residue wanted on the 8th), lower `w8` (pitch). V3, V4 fast, but the shank wall falls to 0.4 mm: not buildable. New term `wall` (mm). V15, V16 (throat 4.4 mm) lose: less F4 relief or one note +7 %.
- N9.json = V13: `mopt.py V13 base=bach15 kind=damp cup=0 fine=1 vd=2 lo=6 wp=2 wr=.2 pr=20 ang=6 wa=3 sh=-10 pos=59 lmax=0 rs=6e7 rmin=5e7 tol=0 t5=.5 thr=2.35 wall=1.02 p0=N8 t6=1.5 t8=2 w8=3`. Windows as N8.
- Three lips, steps 0-3: no note above +5 % on the lip mean; attack of the 8th 0.96-1.01, worst of the usual fingerings 1.04; the tune: 45 ms at 90 dB. Price: the 8th is back at the reference pitch (-3 to +3 c, N8 +7 to +14), relief a little smaller step for step (step 2 = N8 step 1), air +3/+12/+15/+20 %.
- Pitch of the 8th against attack: same line as before; a better 8th in both was not found.
- Only the V designs are kept; part of their screening results is in commit 9ea5aac.
- The user compared the rendered 8th (reference, N8, N9) and found N9 improved; N9 is the current design.

## Better than ordinary, not only differently balanced? Pitch as the goal: abandoned
The user's objection: N9 is another balance, not a better mouthpiece. First try: correct the pitch of the partials with the inner shape (screening not kept in this folder).
- At no loss of peak height the gain is about 2 c in the middle register and 5 c on the 8th.
- Full correction costs about 7 dB of the peaks, attack up to 2.8 times slower, resistance of the 6th up to 2.4 times. A trade again.

## Rim and flexibility in the literature
- Rim: no controlled comparison of rim shapes was found. A rim raised at the sides is already patented (JP4837008, text without data); the Wedge (US7893333) does the opposite. Pressure film on horn players showed more load on the lower lip (review in J. Acoust. Soc. Jpn. 67(9), 415-420, 2011); 31 trombonists showed all types, unrelated to skill (Forum Acusticum 2025, 000336).
- Lip slurs: Logie (thesis, Edinburgh 2012, two players, mostly horn): 70-100 ms for upward slurs in the low register; the character follows the player, not the horn. No study found that varies cup, throat or backbore and measures slurs.
- "Flexibility" in the Vienna blind tests means bending pitch and timbre, not slurring (search summary only).
- Norman et al. (ISMA 2010): two old horns with equal Q but different ease of bending; the authors suspect the resonance near the 2nd harmonic. This is what the next section tests.

## Does the resonance one octave up set how far a note can be bent? (flex/, computed): no lever, abandoned
Measure: `run` of slot.py, the pitch range over the longest unbroken row of lip settings.
1. One resonance changed at a time (`flex/surg.py`, bach15, open, three lips). Octave resonance x0.5 / x1.5: partial 3 x0.67 / x1.33 (mean of lips), partials 5 and 6 within a few per cent, partials 2 and 4 mixed. The note's own peak x0.7 / x1.4: x0.88 / x1.14 over all partials.
2. Ordinary shapes (`flex/shapes.py`, 42 notes, lips B and H):

| shape | all notes | partials 2 3 4 5 6 8 |
|---|---|---|
| cup 1.2 mL | 0.98 | 1.00 0.97 0.94 0.97 1.01 0.99 |
| cup 1.4 mL | 1.02 | 1.01 1.04 1.06 1.02 1.01 0.98 |
| throat 4.0 mm | 1.00 | 1.03 1.01 1.00 1.00 0.99 0.99 |
| backbore up to 10 % wider | 0.98 | 1.06 1.00 0.92 0.96 0.98 0.99 |

- Scatter of one note from a 0.2 % bore change: 1-3 %. Over these shapes a stronger octave resonance goes with a slightly narrower range on partials 4 and 5 (correlation about -0.8), the opposite of the idea. N9 step 2: 0.98-1.08.
- **Fault in the measure:** slot.py and ptest.py keep only pitches within 150 c of the resonance. For the 8th, 71 % of the reference cases lie within 15 c of that 300 c limit, so every earlier statement that the slot width of the 8th is unchanged is not supported. The other partials are not at the limit.

Conclusion (superseded by the next section): with the present model and literature no inner shape is expected to be better than an ordinary mouthpiece in everything. N9 stays as an option with a lighter middle register that needs more air.

## N10: the measure corrected, the backbore set free (backbore/) - comparison unfair, see the next section
The user's objection: R = pressure / flow rewards a design that wastes air. New measure: air work (flow x pressure) at equal loudness, 85/90/95 dB, against bach15. N9 step 2: 1.20 / 1.22 / 1.21 (lips B/A/H, open and 12), so the "lighter" N9 costs a fifth more work.
- **Lossless resonators:** 20 designs with one or two on Q1 (0.94-0.98) never beat Q1 (0.93), and they spoil a better backbore. Up to three, with place, neck and tuning free, moved a chosen partial by 0.1 dB or 4 c at most when the others were held within 0.5 dB / 5 c. About 1000 trials per goal: not a proof.
- **Backbore:** 65 free shapes from Q1, scored with lip B, gave c08 (0.90), but its 8th (+7 c) is 7 % (worst 11 %) slower with lip H. New limits: 8th-4th at most +3 c, onset of the 6th at least -0.6 dB. Then 35 designs with all three lips, a Gaussian-process prediction per note, 8 of the predicted designs computed: N10. The gain has levelled off (0.93 mean of lips, open and 12).
- **Exit step to the leadpipe:** 3-4 % in the exit radius changes 0.1 %.
- **Lip off its best tuning by up to 60 c (lipc.py, lip B):** Q1 0.93, c08 0.92, Schilke 16C4 0.91 with one note at 1.33. Not run for N10.
- **N10, 42 notes, air.py:** mean 0.94 / 0.94 / 0.96, heaviest note 0.98 / 0.99 / 0.99. Attack of the 8th 1.00 / 1.01 / 1.03, worst 1.06; 6th 1.01 / 1.00 / 1.03.
- **Frost's other 11 measured backbores (3.66 mm, same cup, open and 12):** none has every note below 1. Schilke 16C4 has the best mean (0.93 / 0.92 / 0.95) but notes up to 1.12, and its 8th is +21 c.
- **Bore error:** radius -0.05 mm: heaviest note 0.98 / 1.00 / 0.98. Radius +0.05 mm: 0.95 / 1.02 / 1.05.
- **Not known:** whether a player feels 4-6 %; loud playing with wave steepening; other cups and horns. AR Resonance and Shires shapes are not published, so they were not compared.

## Correction: N10 had a smaller cup than its reference
Q1, the start of the N10 search, uses the 1.2 mL cup. To 14 mm depth: bach15 1.306 mL, Q1 and N10 1.216 mL. The statement "same cup" was wrong, and the comparison with Frost's backbores (1.3 mL cup) was unfair too.
- 42 notes, lips B/A/H, against bach15: bach15 with the 1.2 mL cup (bach15_v12) 0.95 / 0.96 / 0.96; N10 0.94 / 0.94 / 0.96. N10 against bach15_v12: 0.98 / 0.98 / 1.00, heaviest note 1.03 / 1.04 / 1.04.
- Cup, throat and backbore free, cup volume -0.1 mL more (rq401, 1.12 mL): 0.90 / 0.91 / 0.93. Open and 12: its cup with the reference backbore 0.907, its backbore with the reference cup 0.978. The cup does most of it, and it always ran to the smallest volume allowed.
- Search again with the reference cup (three rounds, about 40 designs): identical cup 0.98; cup shape free at the same volume (-0.02 mL) 0.965 on open and 12 (svA01), but 0.97 / 0.97 / 0.99 on 42 notes with notes up to 1.04 / 1.09 / 1.01. Score noise about 1-2 % per note.
- A first repeat of this search used a wrong volume integral (cup 0.045 mL too large) and found no gain; those designs are the rv* entries of s3_*.json.
- Lesson: air work at equal loudness alone also favours small cups. Tone must enter the measure, or the cup volume must be held.

## The lip in the centre, cup fixed (soft/)
Measure (`soft/sf.py`): air work at 90 dB averaged over lip tunings +-90 c around the best one (Hann window; a tuning that does not sound counts 3 times the best). Cup identical to bach15; tone limit = mic pressure per lip flow at the harmonics below 3 kHz, linear model. Noise about 1 % on the mean, 3-5 % on one note with lip B.
48 designs, three lips, open and 12, limits: 8th-4th at most +3 c, onset of the 6th -0.6 dB, tone 1 dB. Lips B/A/H:

| | soft work | 8th-4th | tone, dB | attack of the 8th, mean, lips B / H |
|---|---|---|---|---|
| g341, limit +3 c | 0.96 / 0.98 / 0.98 | +3 c | 0.3 | 1.00 / 1.02 |
| p0720, limit +7 c | 0.94 / 0.95 / 0.96 | +7 c | 0.7 | 0.99 / 1.06 |
| Bach 7C backbore (Frost) | 0.95 / 0.97 / 0.96 | +7 c | 0.9 | 1.00 / 1.06 |
| Bach 117 | 0.92 / 0.96 / 0.95 | +11 c | 1.2 | 1.01 / 1.11 |
| Schilke 16C4 | 0.88 / 0.91 / 0.92 | +21 c | 1.7 | 1.04 / 1.23 |

- g341 on all 42 notes: 0.972 / 0.976 / 0.980, no note above +1 %. The first shape here that is nowhere clearly heavier with an equal cup, but the gain is 2-3 %.
- Every good design sits on the +3 c limit. Ease away from the best tuning, width of the octave and attack (lip H) move together; the free shape beats an existing backbore of the same attack by about 1 % only.
- Runs with the limits set to +11 and +21 c returned nearly the p0720 shape (one short start each, and the worst-note penalty holds it back): the wide end of the trade was not searched.
- Not varied: cup shape at equal volume, total length (87.3 mm). Bore error of g341 not tested.

## Same note, same loudness (soft/pm.py): correction after an outside review (docs/review-2026-12-27.md on main)
The review is right on two faults of air.py and soft/sf.py: the lip tuning is chosen free, so the designs may sound at different pitches, and averaging over 85/90/95 dB hides single conditions. Its numbers for Q1 and N9 were repeated and agree.
Test: open, 2, 12, partials 2-6 and 8, three levels; each design gets its own tuning slide (partials 3 and 4 in tune), then every note is lipped to equal temperament. Air work against bach15, lips B/A/H; conditions above +5 %; conditions that can be played in tune (reference 54/48/52 of 54):

| | air work | above +5 % | playable in tune |
|---|---|---|---|
| bore error of 0.2 % (noise) | 1.00 / 1.00 / 1.00 | 0 / 0 / 0 | 54 / 48 / 52 |
| g341 | 0.98 / 0.99 / 0.98 | 2 / 2 / 0 | 53 / 46 / 52 |
| bach15 with the 1.2 mL cup | 0.97 / 0.97 / 0.95 | 1 / 1 / 0 | 54 / 46 / 53 |
| Q1 (1.2 mL cup) | 0.95 / 0.96 / 0.95 | 0 / 0 / 0 | 51 / 45 / 52 |
| Schilke 16C4 | 0.96 / 0.98 / 0.96 | 2 / 4 / 5 | 49 / 39 / 51 |
| N9 shut | 1.03 / 1.04 / 1.03 | 12 / 7 / 9 | 54 / 47 / 53 |
| N9 step 2 | 1.22 / 1.22 / 1.20 | 51 / 45 / 46 | 53 / 50 / 54 |

- The gain of g341 falls to 1-2 %, worst condition 1.13. The statement "no note above +1 %" holds only at 90 dB with the lip tuning free.
- The mean leaves out what cannot be played, so designs with fewer playable conditions look better than they are.
- Noise of this measure is about 0.3 % on the mean: better than the free choice, and to be used from now on.

## Length, cup shape and backbore together (length/)
Measure as in the last section, with the tuning slide moved in the model until open partials 3-5 agree with bach15. Open and 12, partials 2-6 and 8, three levels, three lips. Noise about 0.5 % on the mean, 3 % on one condition.
- Length alone: 7 mm shorter 0.98 / 0.99 / 0.98, but 8th-4th +12 c and a weaker onset of the 6th; 8 mm longer 1.04 (lip B only).
- 64 designs, cup volume held at 1.306 mL. With pitch, onset and tone held near the reference: 0.98-0.99 (k421, k301), 2-5 conditions of about 105 above +5 %, 2-3 lost. Length stays within 85-93 mm and brings nothing.
- Limits dropped, one design each, lips B/A/H:

| dropped | air work | worst |
|---|---|---|
| pitch (limits wide, not removed) | 0.99 / 0.99 / 0.98 | 1.15 |
| onset | 0.99 / 0.99 / 0.99 | 1.16 |
| tone | 0.99 / 0.99 / 0.99 | 1.17 |
| pitch and onset | 0.95 / 0.96 / 0.98 | 1.25 |
| all, cup free | 0.94 / 0.96 / 0.97 | 1.29 |
| all, cup as bach15 | 0.95 / 0.97 / 0.98 | 1.33 |
| Schilke 16C4 backbore, for comparison | 0.96 / 0.98 / 0.97 | 1.22 |

- Even without limits the search ends near an existing wide backbore. In this model, at equal cup volume, shape gives 1-2 % for nothing and 3-6 % against slower high notes; no new shape stands out from those on sale.
- Open question before any further optimisation: whether air work, or anything in this model, ranks mouthpieces the way players do.

## Which number follows the players? Intonation, not air work (length/inh.py, ih2.py)
- Petiot, Poirson, Gilbert (ICED 2005, hal-05614216): one trumpet, 12 interchangeable leadpipes, 10 professionals who could not tell which leadpipe they had. In the training session (4 leadpipes, 3 repeats) the product effect was significant for intonation, a test note, medium and high register and timbre, but **not** for response, centering and low register.
- From their table 3 (peaks 2-10 and the intonation score) computed here: rms departure of the open resonances 2, 3, 4, 5, 6, 8 from a harmonic row, 10-19 c, against the score: r = -0.80, rank correlation -0.87, p < 0.001, n = 12. Also 8/4 alone: +0.68. The authors fit the same idea with R2 = 0.70. The choice of this one number was made after seeing the data; several were tried.
- Limits: leadpipes, not mouthpieces; the score is for intonation, not for ease; the leadpipe dimensions are not published, so the model could not be checked on those shapes.
- Same number in our model, same cup: Schilke 16C4 17.6, Bach 117 19.7, 7C 20.3, 24 21.5, **reference Bach 10 22.2**, Schilke A (SA) 29.6, N9 step 2 22.3. Tight backbores are out of tune (8th flat), open ones better: the claim of AR Resonance. The limit "8th-4th at most +3 c" of the last searches shut out this direction.
- Search for the least departure at a given loss of onset (linear; cup fixed; length up to 93.3 mm, always at that limit). All notes of 5 fingerings against equal temperament, onset of the 6th / 8th open, air work lips B/A/H:

| | rms open | rms 30 notes | onset 6th / 8th, dB | air work |
|---|---|---|---|---|
| Bach 10 | 22.2 | 22.7 | 0 / 0 | 1 |
| Bach 24 | 21.5 | 22.6 | -0.3 / +1.1 | - |
| Bach 117 | 19.7 | 21.7 | -1.0 / +1.9 | 0.98 / 0.98 / 0.98 |
| Schilke 16C4 | 17.6 | 20.9 | -2.0 / +2.3 | 0.96 / 0.98 / 0.97 |
| ih0.6 | 19.2 | 20.3 | -0.6 / +1.0 | 0.99 / 0.99 / 0.98 |
| ih1.2 | 17.4 | 19.4 | -1.2 / +0.6 | 0.96 / 0.96 / 0.97 |
| ih2.6 | 13.2 | 17.3 | -2.6 / +0.1 | 0.93 / 0.95 / 0.95 |

- First shapes that beat ordinary ones on intonation and air work together, at a smaller or similar loss of onset of the 6th. Price: tone change 1.5-3.4 dB, onset of the 8th with valves down 0.8-2.7 dB, slide 16-23 mm further in, some conditions up to 1.07-1.27 heavier. Attack time not yet computed.

## Better intonation with nothing worse than the Schilke 16C4 backbore (length/ih6.py, vs.py, refl.py, dc.py)
- Goal: least rms pitch error of 30 notes (5 fingerings, partials 2-6 and 8, equal temperament). Limits, all against the Schilke 16C4 backbore on the same cup: onset of each note incl. partials 9, 10, 12 (0.05 dB), peak height (0.3 dB), tone distance from the reference, pitch of the high partials, slide at most 10 mm (or 4 mm) further in. The slide limit is an assumption.
- Lips B/A/H, against the Schilke backbore:

| | error, c | slide, mm | air work | worst condition | real attack 6th, 8th |
|---|---|---|---|---|---|
| Bach 10 | 22.7 | 0 | | | |
| Schilke 16C4 | 20.9 | -2.4 | 1 | | 1 |
| h3, no chamber | 20.6 | -4 | 1.00 / 1.00 / 1.00 | 1.06 | 1.00-1.01 |
| e0, no chamber | 20.05 | -10 | 1.00 / 1.00 / 0.99 | 1.05 | 0.98-1.00 |
| h1, 0.03 mL chamber | 19.9 | -10 | 1.03 / 1.03 / 1.02 | 1.14 | 0.99-1.02 |
| f3, 0.37 mL chamber | 19.1 | -10 | 1.22 / 1.20 / 1.18 | 1.52 | 0.95-0.99 (B, H) |

- So shape alone gains 0.3-0.8 c of 20.9 over a mouthpiece one can buy. In the leadpipe data (slope 0.3 points per cent of open-note error) that is about 0.1-0.2 points of 10: not a difference a player would notice. A chamber improves pitch but costs air.
- Giving up one limit at a time (from 20.5 at 4 mm slide): onset 0.5 dB -> 20.3, 1 dB -> 20.1, tone free to 2.8 dB -> 20.5, slide 20 mm -> 19.1. Only the slide, i.e. moving length from the cylindrical slide into the mouthpiece, matters.
- Error of the 2-3 fingering is 28.6-29.6 c in every design: that is the trumpet, not the mouthpiece.
- **Fault in the player:** play.modes can miss the strongly damped pole of a chamber. Impedance errors 10-45 % in some bands for test shapes with 0.2-0.28 mL and for three earlier trial shapes; their air work is void. The overall `z` error printed stays near 3-14 % and does not show it. dc.py prints the error by band. f3, N8 step 1 and N9 step 2 (open) are fitted well; h1 up to 3 % between 1 and 2.2 kHz.
- refl.py is a second player without poles or fits (reflection function). It gives f3 +20 % over the same bore without the chamber (partial 4), as the modal player does: the cost of the chamber is real in this lip model.
- All of this on one trumpet model (refT2).

## A smaller chamber: about half the cost, two thirds of the gain (length/ih6.py, rs.py)
- Same goal and limits, chamber capped at 0.10-0.26 mL. Error of 30 notes against the size: none 20.05, 0.08 mL 19.8, **0.16 mL 19.28 (n57)**, 0.18-0.21 mL 19.3, 0.37 mL 19.1. Beyond 0.16 mL little is gained.
- n57: six necks of 0.42 mm diameter, 12.9 mm long, 57 mm from the rim, 0.158 mL; length 87.0 mm; throat 3.60; slide 10 mm further in (assumption).
- Air work against the Schilke 16C4 backbore, lips B/A/H. Modal player: 1.06 / 1.07 / 1.05, worst condition 1.16-1.18. Reflection player, open notes only, same pitch: 1.05 / 0.99 / 1.05; each at its own easiest pitch: 1.10 / 1.04 / 1.09. Against Bach 10, modal: 1.01 / 1.04 / 1.03, worst 1.16-1.30.
- Real attack of the 6th and 8th against the Schilke backbore, mean 0.96-1.00, worst 1.00.
- The modal fit of n57 is off by 4-5 % between 200 and 1500 Hz (missed chamber pole, see above); hence the second player.
- Not checked: losses from fast air in the necks at loud playing (linear estimate about 8 m/s at 2 kPa, 500 Hz), sensitivity to machining errors, other trumpets.

## Does n57 hold? Other horns, machining errors, loud playing (length/horns.py, jet.py, hw.py)
- **Other horns:** 48 variants of the one horn model, smooth random errors of the bore (sd 3 % in radius, first 30 cm and last 60 cm). n57 has less pitch error than the Schilke backbore in 48 of 48 (mean -1.3 and -1.4 c, range -2.7 to 0.0), e0 also in 48 of 48. Against Bach 10 the means are 21.6 / 24.9 and 19.8 / 23.3; single horns can go the other way at a small margin for the plain shapes. Air work on 4 of them (reflection player, lip B, partials 3, 4, 6): +6 to +7 % at the same pitch, +10 to +12 % at the easiest pitch, as on the first horn. These are variants of one digitised trumpet, not measured other makes.
- **Machining:** 60 random copies, bore diameter sd 0.05 mm (8 mm grid), neck diameter 6 %, length 2 %, volume 4 %: 19.28 +- 0.10, worst 19.53. Onset at most 0.35 dB and peaks at most 0.7 dB under the Schilke backbore.
- **Loud playing:** quasi-steady loss in the necks (coefficient 1.5, equivalent linear resistance). Neck speed about 4-8 m/s at 85 dB, 7-22 at 95, 34-49 at 105. Error by impedance peaks: 18.84 quiet, about 18.95 at 95 dB, about 19.1-19.2 at 105 dB, necks fully blocked 19.74; Schilke backbore 20.65 by the same measure. Air work with the loss of 95 dB: +4 % (without it +6 %).
- **Slide:** with at most 7 mm / 4 mm further in: 19.5 (p7) / 19.8 (p4a) c; air work open notes, reflection player, lip B, 1.06 at the same pitch, 1.09-1.10 at the easiest.

## A shape that can be made: R1, without a chamber (length/ih7.py, mk8.py, fin.py, draw.py)
- n57 has a narrow neck, a cup with steps and six 0.42 mm holes. Rules here: bore of the front part only widens up to a joint, the rear part only narrows, necks as three slots 0.25 x 1.1 mm on a spigot (modelled as six round necks of radius 0.207 mm; the exact slot was not computed), slide at most 10 mm further in, nothing worse than the Schilke backbore as before.
- Free smooth curves with a stepped cup reach 19.1 c (t4), but that cup has a ledge 3 mm below the rim and is dropped. With the reference cup and straight pieces only: chamber 19.7 (c10), **no chamber 20.1-20.2**. Half of n57's gain came from shapes one would not make. The chamber is then worth 0.5 c for about 5 % more air (figure of n57, not computed for c10), so it is dropped.
- **R1** (diameters): reference cup to 8.6 mm; 3.60 from 10.2 to 23.5; cone to 6.25 at 27.5; 6.25 to 62.0; 8.90 at 62.6; 8.70 at 69; 8.15 at the end, 88.3. Cup 1.30 mL. Wall 0.8 mm at the tip (9.74 mm outside), about 1 mm elsewhere in the shank. One piece: drilled from the tip, the widening at 62 mm needs a small boring bar.

| lips B/A/H | R1 against the Schilke backbore | against Bach 10 |
|---|---|---|
| pitch error | 20.24 against 20.89 c | 22.68 |
| air work, mean | 1.01 / 1.00 / 1.00 | 0.96 / 0.98 / 0.97 |
| worst condition | 1.06 / 1.02 / 1.03 | 1.04 / 1.23 / 1.14 |
| real attack 6th, 8th, mean | 0.98-1.00 | 1.03-1.19 |

- 48 horn variants: less error than the Schilke backbore in all, mean -0.5 to -0.6 c. 60 copies with bore errors of 0.05 mm (sd): 20.25 +- 0.08, worst 20.48. Slide 8.6 mm further in than Bach 10; versions for 7 / 4 mm: 20.4 / 20.6.
- So R1 is a Schilke-class backbore with about 3 % less pitch error: safe, but not a step a player would notice over the Schilke. Against Bach 10 the error is 11 % smaller and air 2-4 % less, at a slower attack, as with the Schilke itself.

## Predictions before playing (predict/)
- Search stopped after the review of 2026-12-28; R1 kept for comparison. Metrics and rule were committed first, then 11 commercial backbores and R1 were computed against Bach 10, with six copies of Bach 10 (bore errors 0.05 mm) as the null.
- Clear predictions only for the wide Schilke 16C4 and R1 (less air, but higher starting pressure and slower attack from the 5th up), the tight Schilke 14A4A (the opposite), Bach 7E and Yamaha Mark Gould. Seven others: practically the same.
- R1 therefore is not "easier" than Bach 10 in every respect: soft high entries need 9-12 % more pressure in the model.

## Less air and a quicker attack together: the cup (predict/cmp.py, tone.py; after the stored predictions)
- The owner reports from own experience (not blind): Shires 1-1/2C and AR Resonance both take less air; the Shires also speaks quicker, the AR sounds good. With the cup fixed, no backbore gives both by the rule, so cup and throat were varied.
- Against Bach 10 (cup 1.26 mL to 10 mm), means over lips B / A / H:

| shape | attack | air work | 30-note pitch error (Bach 10 22.7) |
|---|---|---|---|
| cup 1.11 mL | 0 / 0 / +1 % | -7 / -6 / -7 % | 23.3 c |
| cup 1.11 mL + Yamaha Mark Gould backbore | -3 / -3 / -2 % | -3 / -4 / -5 % | 24.8 c |
| cup 1.11 mL + Yamaha 13A4A backbore | -1 / -1 / -1 % | -5 / -6 / -5 % | 24.0 c |
| cup 1.41 mL (lip B) | +1 % | +9 % | 22.3 c |

- Throat 3.86 instead of 3.66 mm: attack 0, air 0 (lip B). Rounder throat entrance: 0.
- So the model has two axes, backbore and cup. A smaller cup with a slightly tight backbore gives less air and a quicker attack; the price is pitch and a cup outside the asked 1.2-1.4 mL, about 1 dB more above 800 Hz (cup alone), and a narrower range of lip tuning on the 3rd (40-60 c). The effects are small. No dimensions of the Shires or AR are known, so this is one possible reason, not an explanation.
- AR Resonance: [dealer's guide](https://tcgakki.com/en/pages/arresonance): cups B-Lead on the same rim, five backbores Lead-L, throat 40 (#21) or 42 (#19); its cup B, deeper, is said to be softer and to respond well high up. In the model a bigger cup takes more air and leaves the attack unchanged.

## Shires 1.5C: what is published, and the bowl cup (predict/designs bowl, bowlS, vcup, a0)
- Shires' own trumpet mouthpiece chart (image supplied by the owner): USA 1.5C throat 27 (3.66 mm), length 3.431 in (87.15 mm), shank 0.385 in, 3.25 oz (92 g), backbore "standard"; versions 24/24 and 26/24 have throat 24 (3.86) or 26 (3.73) and backbore 24. Throat and length equal our reference (3.66, 87.3 mm), so for the plain 1.5C the difference must lie in cup, backbore, rim or mass. The chart does not give the cup.
- A player on Trumpet Herald (viewtopic.php?p=1453724, read only through a search summary) calls the 1.5C cup very bowl shaped with a tight throat entrance.
- Drawn as an assumed bowl on the Bach 10 backbore, against Bach 10, means over lips B / A / H:

| shape | attack | air work | 30-note error (Bach 10 22.7) |
|---|---|---|---|
| bowl, same volume (1.31 mL to 14 mm) | -2 / -4 / -2 % | +1 / 0 / -1 % | 23.2 c |
| bowl, 1.20 mL | -2 / -3 / -2 % | -4 / -5 / -6 % | 23.7 c |
| V shape, same volume (lip B) | 0 | 0 | 22.8 c |
| a0 (length/ih9.py: free cup and backbore, 1.25 mL to 14 mm, no lowered onset allowed) | -2 / -1 / -1 % | -3 / -3 / -4 % | 21.4 c |

- A bowl speaks quicker at equal volume; slightly smaller it also takes less air. That agrees with what the owner reports of the Shires, but the bowl is assumed, not measured, and the report was known beforehand: consistent, not a test.
- a0 is better than Bach 10 in all three means. Single conditions can be up to 4 % heavier (lip B). It is 92.3 mm long, 8.0 mm wide inside at 70 mm and 7.0 mm at 89 mm (undercut: hard to bore from one end). Not yet checked: walls, machining errors, other horns, the 0.5 mm finish of the attack rule. The null copies vary by up to 0.5 % in mean attack and 1.1 % in mean air work.
- Sources supplied by the owner on 2026-12-28: [Jim Fox's charts](https://mouthpieceexpress.com/blogs/resources/jim-foxs-ultimate-mouthpiece-comparison-charts-trumpet) order models by rim diameter only (Bach 1.5C and 3C "as measured": 17.02 and 16.89 mm; the page itself warns of about 0.5 mm); no cup, and neither Shires nor AR Resonance is listed. [Yamaha's catalogue](https://data.yamaha.com/files/download/brochure/6/1267056/WA-37R.pdf) (p. 6-11) gives rim diameter, throat (3.65 mm for most trumpet models, 3.72 and 3.88 for a few) and classes, no cup volume. It says a U cup with a sharp shoulder gives "easy-to-play resistance and a well-defined, bright sound", a V cup low resistance and a soft, dark tone. That is the maker's general statement, not data. It fits the quicker attack of our bowl; our V shape, however, came out the same as the reference.

## Easy to bore: smooth cup + backbore that only widens (length/bw.py, hb.py; designs w*, v*)
- 8 numbers only (cup curve, throat end, five widening steps, length), throat 3.66 mm, shank wall kept at 1.0 mm or more for an assumed 9.78 mm tip and 1:20 taper. Search: least 30-note pitch error with no note's onset gain below Bach 10 by more than a set amount.
- Against Bach 10, lips B / A / H:

| shape | attack | air work | 30-note error (22.7) | cup |
|---|---|---|---|---|
| **v1** | -1.5 / -0.3 / +0.3 % | -5.4 / -5.0 / -5.8 % | 22.0 c | 1.20 mL to 14 mm (reference 1.31), ordinary depth |
| v2 | +0.3 / +1.3 / +2.8 % | -6.4 / -5.7 / -5.7 % | 21.4 c | same cup |
| v3 | -0.8 / -0.8 / -1.3 % | -0.1 / -0.7 / -1.2 % | 21.8 c | reference cup |
| w1 | -1.2 / -0.1 / 0 % | -6.7 / -6.4 / -6.7 % | 21.6 c | bowl, 1.20 mL, throat reached at about 6.5 mm |
| w1 cup + Bach 10 backbore | -2.1 / -2.8 / -1.8 % | -3.7 / -5.0 / -5.5 % | 23.7 c | |
| w1 cup + Schilke 16C4 backbore | +1.1 / +4.5 / +6.2 % | -8.1 / -6.4 / -7.1 % | 21.8 c | |
| cup cS (1.16 mL) + Bach 10 backbore | -0.3 / +0.5 / +0.7 % | -6.8 / -6.4 / -6.7 % | 23.3 c | |
| Schilke 16C4 backbore, reference cup | +4.1 / +6.6 / +10.3 % | -4.4 / -2.3 / -3.1 % | 20.9 c | |

- w1 withdrawn: so shallow that the lips could touch the bottom, which the model does not contain. v1 is the candidate.
- v1: 24 altered horns: pitch error below Bach 10 in 24 of 24 (-0.65 c on average), onset gain unchanged. Machining errors were run for w1 only (3 copies: attack within 1.3 points, air within 1.2 points).
- What the comparison says: the saving in air comes from the smaller cup (v3, with the reference cup, saves almost nothing); the backbore's part is to undo the loss of pitch that a smaller cup brings. The Schilke backbore is still better in pitch (20.9 c) but slower in attack and heavier in air than v1.
- Prices of v1: 8th up to 3 % slower (lip H), 8th starts at 2-6 % more pressure, lip tuning on the 6th 0-20 c narrower, tone about 1 dB stronger at 800-2500 Hz and 1.3 dB weaker above 2500 Hz. The gains are a few per cent.

## Candidate z1: 8th and tone also held (length/bx.py; replaces v1)
- As v1, but the throat diameter is free (3.60-3.86), 7 widening steps, onset gain of the 8th at least 0.2 dB above Bach 10 and all others not below it, and a limit on the change of tone (env TN).
- Without the tone limit (y1, y2) pitch reaches 21.2 / 20.7 c, but everything above 2500 Hz falls by about 4 dB: rejected as dull. With it:

| shape | attack B / A / H | air work B / A / H | 30-note error (Bach 10 22.7) | tone by band 200-800 / -1500 / -2500 / -4000 Hz |
|---|---|---|---|---|
| **z1** | -1.5 / -0.3 / -0.7 % | -5.1 / -5.8 / -6.0 % | 21.8 c | 0 / +1.1 / +0.8 / +0.3 dB |
| z1, 3 copies with machining errors | -1.5 to +0.7 % | -5.0 to -6.3 % | 21.5-21.9 c | same within 0.3 dB |
| z3 | -0.3 / +1.0 / +1.6 % | -5.3 / -5.3 / -6.3 % | 21.4 c | -0.1 / +1.3 / +0.8 / -0.9 dB |
| v1 (before) | -1.5 / -0.3 / +0.3 % | -5.4 / -5.0 / -5.8 % | 22.0 c | 0 / +1.0 / +1.1 / -1.3 dB |

- 24 altered horns: z1 better in pitch than Bach 10 in 24 of 24 (mean -0.88 c); no onset lost by more than 0.04 dB. The Schilke 16C4 backbore: mean -2.03 c, but 21 of 24 and up to 2.8 dB onset lost.
- Shape: cup 1.20 mL (to 14 mm), throat 3.60 mm to about 25 mm, then almost steps to 5.8 mm (30-50 mm) and 7.2 mm (70 mm to the exit); 92.5 mm long, tuning slide 4 mm further in; thinnest shank wall 1.30 mm (assumed outside taper). Length and throat stand at the limits of the search.
- The higher starting pressure of the 8th written against v1 (+2 to +6 %) is within what copies of Bach 10 show (up to +7 %): it is no finding.
- Left: lip tuning that holds the 6th up to 20 c narrower, the 8th up to 20 c; pitch still behind the Schilke (20.9 c). The air saving is due to the smaller cup. Gains are a few per cent on computed measures; audible or felt effect unknown.

## How far does the cup size carry (designs s110, s115, z1, s125, s130)
- Each cup got its own backbore under the same conditions as z1 (bx.py, TN 1.2, start v1). Volume to 14 mm from the rim plane; reference 1.31. Against Bach 10, lips B / A / H:

| cup | attack | air work | 30-note error (22.7) | better in pitch on altered horns | tone 1500-2500 / 2500-4000 Hz |
|---|---|---|---|---|---|
| 1.10 mL | -1.8 / -1.0 / -0.8 % | -8.3 / -7.9 / -8.7 % | 22.5 c | 23 of 24 (-0.2 c) | +2.9 / +3.3 dB |
| 1.15 mL | -2.1 / -0.5 / +0.1 % | -7.6 / -7.1 / -7.9 % | 22.0 c | 24 of 24 (-0.7 c) | +1.8 / +1.6 dB |
| **1.20 mL (z1)** | -1.5 / -0.3 / -0.7 % | -5.1 / -5.8 / -6.0 % | 21.8 c | 24 of 24 (-0.9 c) | +0.8 / +0.3 dB |
| 1.25 mL | -1.5 / -1.3 / -0.9 % | -2.0 / -3.5 / -3.2 % | 21.7 c | 24 of 24 (-0.9 c) | -0.1 / -1.5 dB |
| 1.31 mL | -0.8 / -0.3 / -1.3 % | +1.1 / -0.4 / -0.3 % | 21.8 c | 24 of 24 (-0.8 c) | -1.6 / +0.1 dB |

- About 2 % of air per 0.05 mL. Below 1.15 mL the gain flattens, the pitch gain disappears and the sound gets bright. The attack hardly depends on the cup. So under these conditions the effect cannot be made large: 5-8 %. For scale: at equal cup, the measured commercial backbores span about -4 to +14 % in the same measure (lip B).
- z1 stays the candidate: the smallest cup inside the agreed range, and the least change of tone.
- Limits: one start and one kind of shape per cup; the lips' intrusion into the cup is not in the model.

## Correction: tone of z1 above 4 kHz, and blind listening (listen/)
- "Tone within about 1 dB" for z1 held only up to 4 kHz, where the check ended. Per 1 kHz band from 1 to 8 kHz against Bach 10 (mic per lip flow, open): z1 +1.6 -0.9 +1.2 **-3.5 -3.9** -0.3 -0.5 dB; v1 +1.9 -1.4 -0.6 -0.3 -0.9 +1.5 -0.9 dB. In the computed sound at 97 dB the spectral centroid falls on most notes: z1 by up to 15 %, v1 by up to 10 %. So both sound somewhat darker, not brighter, and z1 is the darker one.
- Soft high notes (90 dB): the pitch jumps by about 90 c while the lip is tuned, for Bach 10 as for z1; where the wanted pitch falls into the gap the note comes out 15-29 c sharp. Not a fault of z1 alone.
- Five blind pairs were sent; no result yet.

## Why it is always a trade-off (why/README.md)
- 37 shapes reduce to about two numbers (cup volume, inertance); mouthpiece walls take only 4-10 % of the breath; changing the lip numbers by 20 % improves attack, starting pressure and air together, which no bore shape did. Bore search under a fixed lip is closed.

- **2026-12-28, moving lip area:** swept flow added to the fast player. "Narrower = 17-37 % lower threshold" withdrawn (one-mode lip only). Air-work ranking of bores holds; z1's attack gain does not. New lead: support above and below the opening (area down, width kept) improves attack, lowest pressure, air work and hold together; depends on an ideal support, unmeasured S, and low notes with a slacker lip. `lab/why/README.md` 5-6.

- **2026-12-29, real ledge:** lip plate that can touch and leave a ledge. With soft tissue the gain of the ideal support almost vanishes (0-4 %); a fixed ledge touches on low notes, not on high ones (bulge 3.9 against 0.4 mm). Withdrawn as a design prospect. `lab/ledge`.

- **2026-12-31, force:** ledge idea closed (the player can do the same by closing the lips). Measured mouthpiece force (Kenny 1985, 60 players) rises 6-7 times from G3 to C6. Cup that gets shallower under pressure (patents 1891-1925): air work on high notes -15..-33 % at 2 mm, but about 45 cents sharp. `lab/force`.

- **2026-12-31, moving cup closed:** with the rim moved by the measured force and a longer throat the pitch is right within 3 cents, but low and middle notes need 3-70 % more air work, and the top note gains no more than with a fixed cup 1 mm shallower. `lab/force`.

- **2026-12-31, mouthpipe:** holds 10-22 % of the losses; even a loss-free one could save no more, a real 10 % change moves +-5-9 % between notes and 20 cents of tuning. Closed. `lab/pipe`.
