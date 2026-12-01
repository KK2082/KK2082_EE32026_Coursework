# 4×4 Butler Matrix Array Pattern Script

`patch.py` estimates the radiation patterns of a 4×2 patch antenna array fed by a 4×4 Butler matrix and four Wilkinson dividers, for the 6 GHz Wi-Fi band (EE32026 coursework).

The patterns are calculated at three frequencies:

| Frequency | Meaning |
|---|---|
| 5.925 GHz | Lower edge of the Wi-Fi band |
| 6.175 GHz | Design (centre) frequency |
| 6.585 GHz | Upper edge of the band, including the 2026 Ofcom extension |

At each frequency, the script combines:

1. **Butler matrix output phases**, simulated in Cadence AWR Microwave Office
2. **Single-patch radiation pattern**, simulated in Ansys HFSS
3. **Array factor** from Annex A of the coursework brief

using pattern multiplication:

```
total pattern = element (patch) pattern × array factor
```

## Folder layout

```
.
├── patch.py
├── requirements.txt
├── README.md
├── data/
│   ├── 2D_Gain_LowerboundF.csv   # HFSS patch pattern at 5.925 GHz
│   ├── 2D_Gain_centreF.csv       # HFSS patch pattern at 6.175 GHz
│   └── 2D_Gain_UpperboundF.csv   # HFSS patch pattern at 6.585 GHz
└── asset/                        # figures are saved here (created automatically)
```

The script finds `data/` and `asset/` relative to its own location, so it can be run from any folder.

## Setup

From the project folder (Windows command prompt):

```bat
py -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

On macOS/Linux, use `python3 -m venv .venv` and `source .venv/bin/activate`.

> A virtual environment cannot be copied between computers. If you see
> `did not find executable at ...python.exe`, delete the `.venv` folder and repeat the steps above.

## Running

```bat
python patch.py
```

## Input data

### HFSS patch patterns (`data/*.csv`)

To export each file: open the ff_2D gain report in HFSS, choose the frequency, then **right-click → Export → CSV**. Each file should contain:

- `Theta [deg]`: the angle from broadside
- `dB(GainTotal)` or `dB(RealizedGainTotal)`: the gain in dB
- optionally `Phi [deg]` and `Freq [GHz]`

The script finds these columns by name. If the file contains more than one Phi cut, only the first (Phi = 0°, H-plane) is used. If it contains more than one frequency, only the first is used.

### Butler matrix phases (`patch.py`)

The phases are read from AWR markers on `Ang(S(m,x))` and typed into the script. Each list is in **physical antenna column order**:

| Antenna column (elements) | 1, 2 | 3, 4 | 5, 6 | 7, 8 |
|---|---|---|---|---|
| Butler output port | 7 | 5 | 8 | 6 |

| Input port | Progressive phase α | Ideal beam angle at 6.175 GHz |
|---|---|---|
| Port 1 | −45° | +14.48° |
| Port 4 | +45° | −14.48° |
| Port 3 | −135° | +48.59° |
| Port 2 | +135° | −48.59° |

**Current assumption:** the centre-frequency phases (`CENTRE_PHASES`) are used at all three frequencies. To use the simulated band-edge phases instead, replace `"phases": CENTRE_PHASES` in `FREQ_DATA` with the AWR values at that frequency, in the same column order (port 7, 5, 8, 6).

Optionally, fill in `mags_db` with the AWR `DB(|S(m,x)|)` values in the same order, to use the simulated amplitudes instead of the default loss of −9.35 dB per path.

## Assumptions and limitations

- The element spacing is d = λ₀/2 at 6.175 GHz (≈ 24.3 mm), fixed at all frequencies.
- The patches are oriented with their E-field vertical, so the array steers in the patch H-plane (the Phi = 0° cut).
- The default loss per patch is Butler −6.3 dB + Wilkinson −3.05 dB = −9.35 dB.
- The two patches in each column are fed in phase, which doubles the column's field.
- Mutual coupling between elements is ignored, and every element has the isolated-patch pattern.
- The Butler phases are fixed at their centre-frequency values (see above), so the phase drift of the Butler matrix at the band edges is not modelled.
- With `GainTotal` data, the patch mismatch loss is not included. This matters most at the band edges, where the patch is poorly matched. Use `RealizedGainTotal` exports to include it.

The results are therefore estimates, not full-wave array simulations.

## Outputs

**Printed to the terminal, for each frequency**
- The ideal, array-factor-only and with-patch beam angle for each input port
- The peak array gain for each port
- The crossover levels between neighbouring beams
- The largest sidelobe for each beam
- A summary table of beam angle and peak gain at all three frequencies

**Saved to `asset/`**
- `Butler_Matrix_4x2_Beams_5925MHz.png`, `…_6175MHz.png`, `…_6585MHz.png`: the four beams at each frequency. Solid lines include the patch pattern; dashed lines show the array factor only.
- `Butler_Beam_Squint.png`: the three frequencies side by side, showing beam squint and gain variation across the band.
