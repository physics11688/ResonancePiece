# A real ledge instead of an ideal support (2026-12-29)

`lab/why` section 6 assumed that the support holds the lip perfectly. Here the lip is a half plate with 8 modes that can touch a ledge and leave it (led.c: contact pressure = ka x indentation, plus loss). Without a ledge it agrees with the Rust player within about 1 % (attack about 2 %). Bach 10 bore, open, S 40 mm2, same pitch and loudness (85/90/95 dB) as without ledge. Percent, partials 2 / 3 / 4 / 6 / 8; ledge over everything more than 5 mm above and below the opening.

| ledge | attack | air work |
|---|---|---|
| just touching, soft tissue (ka 1e7 N/m3) | -3 -1 -1 0 0 | +1 +3 +1 +1 (no value for 8) |
| 0.3 mm away | -1 0 -1 0 0 | +2 +1 0 0 0 |
| 1 mm away | 0 | 0 |
| just touching, 100x harder tissue (1e9) | +25 +2 +1 -8 -23 | +85 +63 +40 +24 -28 |
| pressed 0.6 mm into the lip, soft | -4 +2 -4 -11 -10 | -2 -2 +1 +1 -35 |

1. **The gain of the ideal support is not reached.** Flesh is about as soft in thickness as the lip is in bending, so a ledge hardly holds it (ka ~ E/thickness; 8 mm lip, 10-300 kPa: 1e6-4e7). Loss at the contact (tan 1.0 instead of 0.3) makes attack and air work slightly worse.
2. **The order is the wrong way round.** Mouth pressure bulges the lip forward by about 3.9 mm on partial 2 and 0.4 mm on partial 8 (linear plate; large values are only indicative). So a fixed ledge is touched on LOW notes and missed on high ones; "free low, held high" cannot be had from a fixed height. With hard contact the high note gains and the low notes pay with air.
3. A mouthpiece can only push on the lip, not hold it as the ideal support does.

**The -10 / -17 / -15 % of `lab/why` section 6 is therefore withdrawn as a design prospect**; it remains the value for a perfect hold.

Not settled: the pressed-in case, last row. It suggests help on the upper notes and little change on the low ones IF the ledge comes forward only on high notes. The -35 % is a single coarse-grid value next to +1 % on partial 6, so it is not a result yet.

Coarse grids: thresholds in 150 Pa steps, lip tuning in 67-cent steps; attack and work changes below about 2 % and thresholds or hold changes of one step mean nothing.

## The pressed-in ledge, settled (fine.py)
The player's rest opening of the lips was set free (0.05-0.4 mm) with and without the ledge. At the best opening the air work is the same within 5 % at 85 dB and 3 % at 92 dB (partials 6 and 8, ledge pressed 0-1 mm). Pressing a ledge into the lip mainly closes the lips, which the player can do without it. The earlier "-35 %" came from one fixed opening. **Ledge idea closed, fixed or moving.**
