# Using the mouthpiece force (2026-12-31)

## Measured force
Kenny, PhD thesis, University of Strathclyde 1985 ([stax.strath.ac.uk](https://stax.strath.ac.uk/downloads/z316q1857)): 60 trumpet players, long notes, axial force in kg. Lowest and highest note from table 3.7, the others read by eye from figure 3.5 (95 dB). Written pitch.

| dB | G3 | C4 | E4 | G4 | C5 | E5 | G5 | C6 |
|---|---|---|---|---|---|---|---|---|
| 87 | 0.45 | | | | | | | 2.80 |
| 95 | 0.50 | ~0.7 | ~0.95 | ~1.1 | ~1.35 | ~1.85 | ~2.35 | 3.35 |
| 103 | 0.57 | | | | | | | 3.99 |

Pitch changes the force about 6-7 times, loudness about 1.3-1.4 times. Differences between players are large (standard deviation about a third at C6). No effect of proficiency was found on these long notes.

## Prior art: a cup that gets shallower under pressure
[US463084 (1891)](https://patents.google.com/patent/US463084), [US949021 (1910)](https://patents.google.com/patent/US949021A/en), [US1567114 (1925, high notes, with a gear that lengthens the tube to hold the pitch)](https://patents.google.com/patent/US1567114A/en). Machine-read text, partly garbled. No measurements in what was read. So the principle is not new.

## First look: rim moved on the Bach 10 cup (tel.py; about 0.23 mL per mm)
Air work at the same note and loudness, open and 1-2, tuning slide reset per design; %, partials 2 3 4 5 6 8. Pitch: resonances with the slide left alone, cents.

| rim | cup, mL | air work, S 0 | air work, S 40 mm2 | pitch |
|---|---|---|---|---|
| 1 mm out | ~1.5 | +5 +9 +5 +15 +15 +25 | +9 +18 +9 +17 +16 +11 | -4 -7 -14 -21 -24 -12 |
| 1 mm in | ~1.1 | -6 -11 -7 -8 -18 -13 | -8 -12 -9 -6 -19 -7 | +4 +6 +13 +19 +25 +18 |
| 2 mm in | ~0.85 | -10 -21 -18 -18 -33 -28 | -15 -24 -20 -11 -29 -15 | +8 +12 +24 +35 +49 +44 |

Attack and lowest pressure hardly change (0-7 %, one entry +14 %).

- Two millimetres of travel give a large change of air work on the high notes, and the force to drive it is there. Low notes could keep the large cup.
- **Main obstacle: pitch.** High notes go about 45 cents sharp at 2 mm. One millimetre of tube is worth roughly 1.3 cents, so lengthening the tube by the same few millimetres (1925 patent) cannot repair this.
- Also open: tone of the high notes (a shallow cup is brighter), pitch moving with loudness because force does, differences between players, lips reaching the cup, sealing.

## Pitch can be repaired, the ease does not survive it (sl.py, auto.py, pl.py)
Each note is played with the rim at the travel that its measured force gives (none at written C4, full at C6). Only the rim moves; the bore is fixed with a longer narrow throat, which would make high notes flat with a deep cup and brings them back with the shallow one.

Resonances: with 2 mm travel and a throat of 3.2 mm over 25 mm every note is within 3 cents of the plain Bach 10, and the peaks rise by 0.7 (partial 2) to 6.3 dB (partial 8). Force 0.8-1.25 times moves the two highest notes by 26-30 cents.

Played at the same pitch (Bach 10 = 0; %; partials 2 3 4 5 6 8; lip B with S 0 / lip B with S 40 / lip H with S 40):

| | air work | attack |
|---|---|---|
| rim moves 1 mm | +32 +8 +11 +5 -1 -13 / +6 +3 +9 0 +2 -9 / +13 +6 +9 -2 +1 -14 | -2..-4 / 0..-9 / 0..-19 |
| rim moves 2 mm | +71 +28 +37 +26 +17 -5 / +27 +16 +29 +13 +16 -11 / +47 +20 +33 +3 +13 -24 | -4..-9 / -1..-16 / -2..-33 |
| **fixed**, 1 mm shallower, throat 3.2 over 14 mm | +13 -3 +10 -9 -12 -13 / -6 -7 +4 -6 -8 -10 / -6 +4 +2 -4 -10 -16 | -2..-6 / +1..-7 / 0..-14 |

- The moving rim makes low and middle notes heavier and gives the highest note no more than a FIXED slightly shallower cup does.
- The first table (ease -15..-33 % at 2 mm) was without the longer throat. The narrow throat that repairs the pitch takes the air back.
- Is the ease of a shallow cup only its sharpness? No: moving just the tuning slide by -20..+30 cents and playing at the same pitch (shift.py) does not make a plain mouthpiece easier overall. The two are separate effects, but the repair by the throat costs what was gained.
- In the model low notes do not get lighter with a deep cup either, so a moving cup could only serve the tone of the low notes, and that differs by a few dB above 2 kHz.
- Losses by turbulence in the narrow throat are not in the model; they would make it worse.

**Moving cup closed for ease of playing.**
