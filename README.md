# Hydrogen production from ammonia

Ammonia is easier to store and transport than hydrogen, and it can be split back into hydrogen where it is needed. This project models one tube of an industrial reactor that does this and analyzes which operating conditions matter most.

*University project with Niurka Patricio. Tools: MATLAB, Aspen Plus.*

## Approach

- Calculated the theoretical limit of the reaction from NIST data, and checked with Aspen Plus data that treating the gas as ideal is accurate enough.
- Built a reactor model in MATLAB that follows composition and temperature along the tube, using published reaction kinetics.
- Varied feed temperature, wall temperature, heat transfer and pressure one at a time.
- Checked the pressure drop, and tested what happens if hydrogen is removed while it forms.

## Results

- **Heat supply is the main lever at low pressure.** Heating the tube wall by 20 °C raises the ammonia converted from 82.5% to 99.5%. Heating the feed has a much smaller effect.
- **Pressure is a trade-off.** Conversion falls from 82.5% at 1 bar to 40.1% at 40 bar, but the pressure drop calculation shows that a real packed tube cannot run at 1 bar.
- **Removing hydrogen helps most at high pressure.** Removing 90% of it roughly doubles the conversion at 20 and 40 bar.

![Effect of hydrogen removal on ammonia conversion](h2-removal.png)

## Files

- [Full report](report.pdf)
- [Main MATLAB script](Ammonia_decomposition.m)
- [Equilibrium constant function](ammonia_Kp.m) and [heat capacity function](ammonia_cp.m)

## Running the code

Open this folder in MATLAB and run `Ammonia_decomposition.m`. It prints the result tables and draws the figures. The other two files are functions it uses.

## Main source

N. Realpe et al., *Applied Energy* 376 (2024) 124244, [doi:10.1016/j.apenergy.2024.124244](https://doi.org/10.1016/j.apenergy.2024.124244): reactor data and reaction kinetics.
