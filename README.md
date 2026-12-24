# loadline_plotter
## andmarti1424 Vacuum valves loadline plotter

<img src="images/e88cc.png">
<img src="images/ecc85.png">

This is a loadline plotter based on ideas taken from Merlin's Blencowe and VTADIY ones.
This is totally free for you to use it. License is GPLv3.

It draws the anode curves of a triode with its load lines, finds the operating point of a
**common cathode stage with cathode bias**, and calculates gain, impedances, input
capacitance, cutoff frequencies and an estimate of second harmonic distortion.

Included valves: E88CC, ECC81, ECC82, ECC83, ECC85 (6AQ8), ECC99, 12AY7 and 12BH7A.

There are four versions of the ECC85:
 - `ECC85-PHILIPS-1954`: digitized from the 1954 datasheet.
 - `ECC85-PHILIPS-1969`: digitized from the 1969 datasheet, which has more current for the same voltages.
 - `ECC85-MATSUSHITA`: measured curves of a real Matsushita 6AQ8 (unit 1 of tube No. 2). Very similar to
   `ECC85-PHILIPS-1954` (about 6 % more current), which confirms that one as a typical ECC85.
   Its mu (58.5) and ra (9.22 k) in `valves_specs.csv` were measured on the same unit (gm 6.35 mA/V).
 - `ECC85-EH`: from the Electro-Harmonix 6AQ8EH datasheet (current production). It has less current and mu.
   mu and ra in `valves_specs.csv` were calculated from its curves, because the datasheet only has limits.

There are three versions of the 12BH7A. They agree at the typical operating point (250 V, -10.5 V),
but differ up to 30 % at low plate voltage and near Vg = 0:
 - `12BH7A-TUNGSOL-1954`: from the original Tung-Sol datasheet. Its curves start at about 1 mA.
 - `12BH7A-JJ`: from the JJ Electronic datasheet (current production).
 - `12BH7A-EH`: from the Electro-Harmonix datasheet (current production). Curves only up to 300 V.
   mu and ra in `valves_specs.csv` were calculated from its curves.

Capacitances of all three are from the Tung-Sol datasheet, because the others don't have them.

You can [add your own](#adding-valves).

- [Requirements](#requirements)
- [Quick start](#quick-start)
- [The circuit](#the-circuit)
- [Parameters](#parameters)
- [Results](#results)
- [Reading the plot](#reading-the-plot)
- [Exporting](#exporting)
- [What can I use it for?](#what-can-i-use-it-for)
- [Messages](#messages)
- [How it is calculated](#how-it-is-calculated)
- [Limits](#limits)
- [Adding valves](#adding-valves)

## Requirements
I run this on GNU/Linux but you can run it on Windows as well.
 - `python` 3
 - `tkinter (tk)`
 - `matplotlib`
 - `numpy`
 - `pandas`
 - `pillow`
 - `scipy`

```
pip install matplotlib numpy pandas pillow scipy
```

`tkinter` comes with Python on Windows. On Linux it may be a separate package
(`tk` on Arch, `python3-tk` on Debian and Ubuntu).

## Quick start
Run it from the folder of the project, because it looks there for the csv files and the circuit image:

```
python allplotter.py
```

1. Choose the valve.
2. Type the values of your circuit: at least `Vsupply (B+)`, `Ra`, `Rk` and `Rl`.
3. Press Enter, leave the field or press PLOT. The plot and the results are updated.

Use a dot for decimals: `0.47`, not `0,47`.

## The circuit

<img src="images/circuit.jpg">

The resistor in light gray (grid to ground) is not part of the calculations.

## Parameters

The fields in pink are the main ones. Those marked as mandatory can't be empty.

| Field | Mandatory | What it is |
|---|---|---|
| `VALVE` | yes | Valve to use. Changing it also sets `Xmax` and `Ymax` to the defaults of that valve. The other values are kept. |
| `Vsupply (B+), V` | yes | DC voltage at the top of Ra, measured to ground **with the stage working**. If there is a decoupling resistor before Ra, use the voltage after it. |
| `Ra, ohms` | yes | Anode resistor. |
| `Rk, ohms` | yes | Cathode resistor. It sets the bias. `0` means cathode connected to ground. |
| `Xmax, V` | yes | Right end of the plot. It only changes the view. |
| `Ymax, mA` | yes | Top of the plot. It only changes the view. |
| `Ck, uF` | no | Cathode bypass capacitor. Empty or `0` means that there isn't one. See the note below. |
| `Rl, ohms` | yes | Load after Co: usually the grid resistor or the volume pot of the next stage. |
| `input signal, mVpp` | no | Input signal at the grid, **peak to peak and in millivolts**. 2000 is 2 Vpp, or 0.71 Vrms. If it is empty, swing and 2HD are not shown. |
| `Rg, ohms` | no | Grid stopper, in series with the grid. Only used for the high cutoff frequency. If the output impedance of the previous stage is high, add it here. |
| `Co, nF` | no | Output coupling capacitor. Only used for the low cutoff frequency. |
| `Cf, pF` | no | Extra capacitance between anode and grid. It is added to Cga. |

**About Ck:** gain, impedances, swing and 2HD use Ck as an ideal capacitor, so any value
above 0 gives the same result. Its value is only used to calculate `Ck half boost`.

### Checkboxes
| Checkbox | What it does |
|---|---|
| `Cathode loadline` | Shows the cathode line. |
| `input signal swing` | Calculates and shows the swing of the input signal, and its 2HD. |
| `Show interpolation` | Shows the grid curves calculated for both ends of the swing. |

### Buttons
| Button | What it does |
|---|---|
| `PLOT` | Updates the plot and the results. |
| `CLEAR` | Clears the plot. Values and results are kept. |
| `EXPORT` | Saves the plot and the results. See [Exporting](#exporting). |
| `QUIT` | Closes the program. |
| `?` (blue circle) | Opens the help: everything in this README, inside the program. |

## Results

The two result lines under the plot show each result in its own color, so they are easier to find.
If something is wrong, the first line shows the error in red.

### Operating point (no signal)
| Result | What it is |
|---|---|
| `Vak (Vq), V` | Voltage between **anode and cathode**. It is the X axis of the plot. |
| `Va to ground, V` | Voltage between **anode and ground**. This is what you measure with a multimeter. |
| `Iq, mA` | Anode current. |
| `Vgk, V` | Grid voltage relative to the cathode (bias). The cathode is at the same voltage, but positive, from ground. |

### Lines below the plot
| Result | What it is |
|---|---|
| `Specs` | Datasheet values of the valve, from `valves_specs.csv`. |
| `A` | Voltage gain at mid frequencies, as a ratio and in dB. |
| `P` | Anode dissipation, in W. Compare it with Pmax. |
| `anode output impedance` | Output impedance at the anode, without Rl. |
| `cathode output impedance` | Impedance seen at the cathode. Only shown without Ck. |
| `Total_Input_Capacitance` | Capacitance seen at the grid. The Miller part is between parentheses. |
| `2HD` | Estimated second harmonic distortion for the input signal. See [Limits](#limits). |
| `Swing, anode to ground` | Shown next to the `input signal swing` checkbox. Lowest and highest anode voltage to ground with the input signal, and the difference in Vpp. This is the output signal that goes through Co: the amplified signal. Only with `input signal swing` checked and no `Swing:` message. |
| `Vak` | Lowest and highest anode to cathode voltage, and the difference in Vpp. These are the values on the X axis of the plot, because the valve curves use Vak. With Ck it has the same Vpp as the anode to ground swing; without Ck it is a bit bigger. |
| `cathode` (Vpp) | Only without Ck: the cathode swing. Anode to ground swing = Vak swing - cathode swing. See the formula below. |
| `Q: mu, ra` | mu and ra **at the operating point**. They are usually different from the datasheet ones, which are for one specific current. |
| `Cutoff: low (Co)` | Low frequency where the output is 3 dB down (71 % of the voltage), because of Co. |
| `Cutoff: high (Rg)` | High frequency where the output is 3 dB down, because of Rg and the input capacitance. |
| `Cutoff: Ck half boost` | Frequency where Ck gives half of its gain boost, in dB. It is not a -3 dB point: the drop is shown next to it. |

Each cutoff frequency is calculated on its own. If two of them are close, the real one is worse.

When the mouse is over the plot, a label next to it shows the plate voltage and current of that point,
and dashed lines go from there to both axes.
The same values are in red, next to the checkboxes.

## Reading the plot
| Line | What it is |
|---|---|
| Black | Anode curves, one for each grid voltage. |
| Blue | DC load line: every possible point for Vsupply, Ra and Rk. |
| Light blue, dashed | AC load line: the same for the signal, which also sees Rl. |
| Green | Cathode line: the points where Vgk = -Ia x Rk. |
| Red dot | Operating point (Q): where the DC load line and the cathode line meet. |
| Orange | Swing: the part of the AC load line used by the input signal. |
| Orange, dotted | From both ends of the swing to the X axis. The Vak of each end is written next to the axis (the same values as `Vak` next to the `input signal swing` checkbox). |
| Red, dashed | Maximum anode dissipation. Q should be below it. |

## Exporting
Press `EXPORT` and choose a name. Two files are saved with that name:

| File | What it has |
|---|---|
| `.png` | The plot, with the lines that are visible at that moment. |
| `.csv` | The valve, the parameters and all the results, one for each line: name, value and unit. |

 - The extension is added by the program. If any of the two files exists, it asks before replacing them.
 - If a parameter is not valid, nothing is saved.
 - Swing, output swing (anode to ground min, max and Vpp, Vak, cathode and Ia) and 2HD are only included
   if `input signal swing` is checked.
 - The csv follows the regional settings of your computer, so that a spreadsheet can open it
   directly: where decimals are written with a comma, it uses `;` as separator and `,` for
   decimals. Otherwise, it uses `,` as separator and `.` for decimals.

## What can I use it for?
The examples use the values that the program starts with: E88CC, B+ 265 V, Ra 33k, Rk 470,
Rl 1M, Rg 68k, Co 22 nF and 2000 mVpp.

**Check an existing circuit.** Type its values and compare `Va to ground` with your multimeter.
In the example it should be about 96 V. If it is very different, look for a worn valve or a
wrong resistor.

**Choose Rk.** Change Rk and watch how Q moves over the blue line. With 1000 ohms instead of
470, Vgk goes from -2.4 V to -3.8 V and Iq from 5.1 mA to 3.8 mA. A more negative Vgk accepts
a bigger signal.

**Decide if you need Ck.** Compare the results with Ck empty and with `100`:

| | Without Ck | Ck = 100 uF |
|---|---|---|
| A | 19.4 | 27.5 |
| anode output impedance | 12.5k | 4.2k |
| Total_Input_Capacitance | 31 pF | 43 pF |

Without Ck there is less gain and usually less distortion.

**Choose the value of Ck.** `Ck half boost` should be well below the lowest frequency that you
want to amplify. In the example, 1 uF gives 403 Hz, in the middle of the audio band, and 100 uF
gives 4 Hz.

**See the effect of the next stage.** Put its input resistance in Rl. With Ck = 100 and Rl going
from 1M to 47k, A goes from 27.5 to 25.4, and the low cutoff frequency from 7.2 Hz to 141 Hz,
so you would need a bigger Co.

**Find the maximum input signal.** Increase `input signal` until a `Swing:` message appears.
In the example, with Ck = 100, 4000 mVpp is fine and with 5000 the grid goes positive.

**Check the bandwidth.** Look at the cutoff frequencies. With Cf = 10 pF, the high cutoff
goes from 73.9 kHz to 9.9 kHz.

**Compare valves or circuits.** Change `VALVE`: the rest of the circuit is kept. Use `EXPORT`
for each one, and compare the csv files in a spreadsheet.

## Messages
| Message | Meaning |
|---|---|
| `Error: ... is mandatory` / `must be ...` | A field is empty or its value is not valid. |
| `Error: no operating point within the range of the valve curves` | Q is outside of the curves in the csv file. Values are not guessed there. Try another Rk, Ra or Vsupply. |
| `Error: ... valves_data.csv` / `valves_specs.csv` | The data of that valve is missing or wrong. See [Adding valves](#adding-valves). |
| `Nothing to export` | There is an error in the parameters. Fix it first. |
| `Could not save` | The file is probably open in another program, or the folder is read only. |
| `Swing: grid goes positive` | The signal is bigger than the bias: the grid draws current and the signal clips. |
| `Swing: valve cuts off` | The signal takes the current to 0: the signal clips. |
| `Swing: out of range of the valve curves` | The signal goes outside of the curves in the csv file. |
| `(datasheet)` after mu and ra | There aren't enough curves around Q, so datasheet values are used. |

## How it is calculated
Everything comes from the points in `valves_data.csv`. There isn't a mathematical model of the
valve: the program interpolates between the points that you read from the datasheet.

### The curves
- Each grid curve is read as Va as a function of Ia, and joined with a monotone cubic interpolation
  (PCHIP), which goes through every point and never makes waves between them.
- If two consecutive points have the same current (for example several points at 0 mA), only the
  last one is used.
- Curves end at different currents. Above its last point, each curve is extended with the triode
  law, where Va is linear with Ia^(2/3), up to 10 % above the highest current in the file.
  This extension is never used as data by itself: it only helps to interpolate its neighbours
  where it ends, so that there are no jumps.

### Between the curves
For a grid voltage Vg and a current Ia, the program takes the Va of each curve at that Ia and
interpolates across Vg (also with PCHIP), because at constant Ia, Va is almost linear with Vg in a
triode. It is only done where at least two curves reach that Ia with real points and Vg is between
them. Outside of that the result is "out of range": values are never guessed beyond the curves.
`Show interpolation` draws the curves calculated in this way for both ends of the swing.

### Operating point (Q)
The X axis is the voltage between anode and cathode (Vak), so the DC load line includes Rk:
Vak = Vsupply - Ia·(Ra+Rk). The cathode line is Vgk = -Ia·Rk.
Q is the current where the point of the valve with Vgk = -Ia·Rk falls on the DC load line. The
program tries 300 currents from 0 to the end of the load line (or the top of the curves), finds
where the difference changes sign and refines it with Brent's method. Then:
- Vak (Vq) = Vsupply - Iq·(Ra+Rk)
- Vgk = -Iq·Rk
- Va to ground = Vak + Iq·Rk

### Swing
The input signal is a sine of `input signal` mVpp, so each peak is ±mVpp/2000 V. For each peak,
the program looks for the current where the valve meets the AC load line:
- Vgk(Ia) = Vgk at Q + peak - (Ia-Iq)·Rk. The last term is only used without Ck, because then the
  cathode follows the signal.
- Vak(Ia) = Vq - (Ia-Iq)·(Rac+Rk) without Ck, or Vq - (Ia-Iq)·Rac with Ck.
It is solved in the same way as Q, choosing the solution closest to Iq. The messages:
- `grid goes positive`: at the positive peak, Vgk would still be above 0 V where the valve meets
  the AC load line.
- `valve cuts off`: at the negative peak, the valve doesn't conduct anywhere on the AC load line.
- `out of range of the valve curves`: the solution would be outside of the curves.

### mu and ra
They are measured on the curves at Q, as small differences:
- mu = -dVa/dVg at constant Ia = Iq, with Vg from Vgk-0.1 V to Vgk+0.1 V.
- ra = dVa/dIa at constant Vg = Vgk, with Ia from 0.95·Iq to 1.05·Iq.
If one side is out of range, only the other side is used. If that is not possible either, or the
result is not positive, the datasheet values of `valves_specs.csv` are used and `(datasheet)` is
shown next to them.

### Formulas
`Rac` is Ra in parallel with Rl.

| | Without Ck | With Ck |
|---|---|---|
| DC load line | from (Vsupply, 0) to (0, Vsupply/(Ra+Rk)) | the same |
| AC load line slope | -1/(Rac+Rk) | -1/Rac |
| A | mu·Rac / (Rac+ra+Rk·(mu+1)) | mu·Rac / (Rac+ra) |
| Anode output impedance | Ra in parallel with (ra+Rk·(mu+1)) | Ra in parallel with ra |
| Cathode output impedance | Rk in parallel with (Rac+ra)/(mu+1) | not shown |

- **A in dB** = 20·log10(A)
- **P** = Vak·Iq
- **Miller capacitance** = (Cga+Cf)·(A+1)
- **Total input capacitance** = CgAEA + Miller capacitance
- **2HD, %** = 100·|AB-BC| / (2·(AB+BC)). A, B and C are the Vak at the positive peak, at Q and at the
  negative peak: AB = B-A and BC = C-B. A perfectly linear valve gives AB = BC, so 0 %.
- **Output swing.** Each end of the swing has a Vak and an Ia. With Ck the cathode stays at Iq·Rk, so
  anode to ground = Vak + Iq·Rk, and its swing is the same as the Vak swing. Without Ck the cathode
  follows the signal: cathode = Ia·Rk, anode to ground = Vak + Ia·Rk. As Ia goes up when Vak goes down,
  anode to ground swing = Vak swing - Ia swing·Rk = Vak swing - cathode swing.
- **Low cutoff** = 1 / (2·pi·(anode output impedance+Rl)·Co)
- **High cutoff** = 1 / (2·pi·Rg·total input capacitance)
- **Ck half boost** = sqrt(1+Rk·(mu+1)/(Rac+ra)) / (2·pi·Rk·Ck)
  and its drop in dB is 10·log10(1+Rk·(mu+1)/(Rac+ra)): half of the gain lost without Ck, in dB.
- **Pmax line** (red, dashed): Ia = 1000·Pmax/Va, from the `Pmax` line of `valves_data.csv`.

## Limits
- **Results are as good as the curves.** Q and A are reliable. 2HD is only an order of magnitude,
  because it depends on very small differences between points: use it to tell 0.5 % from 5 %, not
  to choose between two similar circuits. It can even go down with a bigger signal.
- Curves are those of a typical valve. Yours may be different.
- It doesn't warn you if Q is above Pmax or VaMax: check it yourself.
- Grid current is not calculated.
- Only for triodes with a resistor as anode load: no transformers, pentodes or cathode followers.

## Adding valves
All you need is to add the curves to `valves_data.csv` and one line to `valves_specs.csv`.
Use the same name in both files.

**1. Curves**, in `valves_data.csv`. One line for each grid voltage, with pairs of voltage (V) and current (mA):

```
#VALVE, GRIDCURVE, Xvalue, Yvalue, Xvalue2, Yvalue2, etc
E88CC, 0, 0, 0, 25, 7, 50, 15
E88CC, -1, 0, 0, 25, 0.7, 50, 5.5, 75, 13
E88CC, -2, 25, 0, 50, 0.3, 75, 4, 100, 10.1, 125, 19
...
E88CC, Pmax, 25, 60, 50, 30, 75, 20, 100, 15, 125, 12, 150, 10, 175, 8.571428571, 200, 7.5
```

 - At least 2 curves, with at least 2 points each. The more points, the better.
 - Voltage and current must go up along each curve. A curve can be split in several lines with
   the same name and grid voltage (for example, measured and extrapolated points): its points are
   sorted by voltage.
 - Start each curve at its last point with 0 mA.
 - Include the 0 V curve. Without it, there won't be results close to Vgk = 0.
 - Read the points carefully around the area where you will use the valve: that is what matters most for 2HD.
 - The `Pmax` line is optional and only for the plot. Current is 1000·Pmax/voltage. It needs at least 3 points.
 - Lines that start with `#` are ignored.

**2. Specs**, in `valves_specs.csv`:

```
valve, Pmax, VaMax, mu, ra, Cga, CgAEA, DefaultXmax, DefaultYmax
E88CC, 1.5, 220, 33, 2650, 1.4, 3.1, 300, 20
```

| Column | What it is |
|---|---|
| `Pmax` | Maximum anode dissipation, W |
| `VaMax` | Maximum anode voltage, V |
| `mu`, `ra` | Datasheet amplification factor and anode resistance (ohms). Only used if the curves are not enough. |
| `Cga` | Capacitance between grid and anode, pF |
| `CgAEA` | Capacitance from grid to all except anode, pF |
| `DefaultXmax`, `DefaultYmax` | Size of the plot for this valve, V and mA |

## Support
Want to help with the project?
Please submit data for more valves or make a Patreon / Paypal donation.
Every dollar helps a lot! Thank you!

<a href="https://www.paypal.com/cgi-bin/webscr?cmd=_s-xclick&hosted_button_id=U537V8SNQQ45J" target="_blank">
<img src="https://www.paypalobjects.com/en_US/i/btn/btn_donate_LG.gif" /></a>
