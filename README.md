# BrazeCore

A compact plate-fin heat exchanger, taken from a problem statement through thermal sizing and strength checks to a full SOLIDWORKS assembly and a drawing set.

**Try it live: [hemavardhanjuvvi.github.io/BrazeCore](https://hemavardhanjuvvi.github.io/BrazeCore/).** Turn the unit in 3D, take it apart, and change the design while the sizing is worked out again.

![Assembly](images/assembly_iso.png)

## Problem statement

Design an air-cooled heat exchanger for the coolant loop of a power electronics cabinet.

| Requirement | Value |
|---|---|
| Heat to reject | 5 kW |
| Coolant | 50 % ethylene glycol in water, 15 L/min, 65 °C at inlet |
| Air | 0.30 m³/s, 35 °C at inlet |
| Air pressure loss, core | 200 Pa or less |
| Coolant pressure loss, core | 20 kPa or less |
| Envelope, excluding mounting rails | 500 × 220 × 90 mm or less |
| Pressure | 5 bar g design, 7.5 bar g test |
| Construction | Brazed aluminium core, welded tanks, drain and vent |

## Result

| | Required | Design |
|---|---|---|
| Heat rejected | 5.0 kW | 5.8 kW |
| Air pressure loss, core | ≤ 200 Pa | 167 Pa |
| Coolant pressure loss, core | ≤ 20 kPa | 0.27 kPa |
| Coolant pressure loss, core and both ports | not specified | 0.76 kPa |
| Size without rails | ≤ 500 × 220 × 90 mm | 490 × 213.4 × 84 mm |
| Dry mass | not specified | 4.88 kg |
| Outlet temperatures | not specified | coolant 58.6 °C, air 51.8 °C |

These are calculated values. Nothing has been built or tested. The two correlations used are normally quoted to within about 20 %. With heat transfer 20 % lower and friction 20 % higher than predicted, the unit still rejects 5.1 kW at 192 Pa. That assumes every coolant layer gets the same flow. [The inlet jet](#the-weak-spot-the-inlet-jet) covers the case where they do not.

Off-design, with the coolant side unchanged:

| Air flow, m³/s | Heat, kW | Air loss, Pa |
|---|---|---|
| 0.20 | 4.55 | 88 |
| 0.25 | 5.22 | 124 |
| 0.30 | 5.81 | 167 |
| 0.35 | 6.32 | 216 |

## How it works

The core is a stack of 14 air layers and 15 coolant layers separated by 0.8 mm sheets. Both layers carry offset strip fins. Every 6 mm the fin is cut and shifted by half a pitch, so the boundary layer keeps restarting and the film coefficient stays high.

![One core cell, exploded](images/cell_exploded.png)

Coolant fin, close up:

![Coolant fin close-up](images/fin_coolant_close.png)

## Design decisions

**The air side sets the size.** It holds 84 % of the total thermal resistance, so that is where the area went: 3.3 m² of air-side surface against 1.2 m² on the coolant side.

**Half-round tanks.** A flat-faced tank with the same 3 mm wall would see about 170 MPa in bending at 5 bar, far beyond what soft aluminium can take. As a half cylinder the wall drops to 7 MPa.

**The flat end caps are the critical part.** They reach 56 MPa at test pressure against a 65 MPa yield, a factor of 1.17. That is acceptable for a one-off hydrostatic test, and it is the first place to add thickness if the pressure rating goes up.

**One tank drawing, used twice.** The second tank is the same part turned 180°. That puts the outlet low, the drain at the bottom of one tank and the vent at the top of the other.

## The weak spot: the inlet jet

`calc/sizing.py` assumes that all 15 coolant layers get the same flow. `calc/layers.py` checks that by solving the core layer by layer. It found a problem with the first design, which had a hose barb with a 16 mm bore. The bore is now 20 mm, for a 25 mm (1 in) hose.

The port sits 39 mm from the core face, so the jet arrives almost undiminished. The two layers in front of it take more than their share of the flow. How much more depends on the dynamic pressure of the jet. The core itself takes 269 Pa to flow through.

| | First design, 16 mm | Now, 20 mm |
|---|---|---|
| Speed in the bore | 1.24 m/s | 0.80 m/s |
| Dynamic pressure | 802 Pa | 328 Pa |
| Pressure loss of both ports | 1.20 kPa | 0.49 kPa |
| Share of the flow in the two layers, 13 % if even | 37 % | 24 % |
| Heat, `sizing.py`, all layers alike | 5.81 kW | 5.81 kW |
| Heat, layer by layer, even flow | 5.79 kW | 5.79 kW |
| Heat, with the jet | 5.63 kW | 5.76 kW |
| Heat, with the jet, heat transfer and friction both 20 % lower than predicted | **4.94 kW** | **5.09 kW** |

With the 16 mm bore, the jet and the worst formula error together put the unit about 1 % below its 5 kW. With 20 mm it stays about 2 % above. The jet case is an upper bound: it puts the whole dynamic pressure on the full width of both layers.

The jet is weaker now, not gone. A 25 mm bore would gain only another 0.04 kW in the last row.

## Strength summary

| Item | Stress at test, MPa | Limit, MPa | Factor |
|---|---|---|---|
| Coolant fin, tension | 10.5 | 35 | 3.3 |
| Air fin, buckling | 12.5 | 53 | 4.2 |
| Parting sheet, bending | 3.2 | 35 | 10.8 |
| Tank wall, hoop | 10.1 | 65 | 6.4 |
| Tank end cap, bending | 55.8 | 65 | 1.17 |

Limits are minimum annealed yield strengths, because brazing and welding remove any temper. The buckling limit is elastic. The port openings in the tank, braze and weld strength, thermal stress and fatigue are not covered.

## CAD

- 10 parts and 3 assembly levels: cell `USH-200`, core `USH-300`, complete unit `USH-400`.
- 125 part instances, every component fully defined, no interferences.
- Each fin has two configurations: `Offset strip` is the real geometry, `Display` is a straight fin with the same section and mass that keeps the full assembly quick to open.
- Exploded views are saved in `USH-200` and `USH-400`.

![Exploded assembly](images/assembly_exploded.png)

| Drawing | Content |
|---|---|
| [USH-D01](drawings/USH-D01.PDF) | General arrangement |
| [USH-D02](drawings/USH-D02.PDF) | Exploded view and parts list |
| [USH-D03](drawings/USH-D03.PDF) | Coolant tank |
| [USH-D04](drawings/USH-D04.PDF) | Hose barb and plug |
| [USH-D05](drawings/USH-D05.PDF) | Mounting rail |
| [USH-D06](drawings/USH-D06.PDF) | Core flat parts |
| [USH-D07](drawings/USH-D07.PDF) | Core stack and fin geometry, 2D (DXF and DWG) |

## Files

| Folder | Content |
|---|---|
| `solidworks/` | Native parts and assemblies, SOLIDWORKS 2026 |
| `drawings/` | PDF, DWG and SLDDRW |
| `step/` | STEP files for other CAD systems |
| `calc/` | Thermal rating and strength checks in Python |
| `demo/` | The live page. Its JavaScript sizing is tested against `calc/sizing.py` |
| `tools/` | Exports the CAD parts in the live page from the STEP file |
| `macros/` | SOLIDWORKS macros that rebuild the parts, assemblies and drawings |

Run the calculations with `pip install CoolProp`, then `python calc/sizing.py`, `python calc/layers.py` and `python calc/strength.py`. The tests need `pip install pytest CoolProp` and Node, then `pytest`. To rebuild the model, set `ROOT` at the top of each macro to a folder that contains empty `macros`, `solidworks`, `drawings`, `images` and `step` folders, then run them in number order. They close every open file, so save your work first; they stop if they find unsaved changes. The drawings macro needs about 5 GB of free memory. Lines with `!` in `macros/log.txt` are things to check. USH-D07 is drawn separately and is not produced by the macros.

## Reference

R. M. Manglik and A. E. Bergles, "Heat transfer and pressure drop correlations for the rectangular offset strip fin compact heat exchanger", *Experimental Thermal and Fluid Science*, 10(2), 171-180, 1995.

Models were made with the SOLIDWORKS educational edition.
