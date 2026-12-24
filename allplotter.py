import pandas as pd
import numpy as np
import math
import re
import textwrap
import tkinter.font as tkfont
import os
import csv
import locale
from matplotlib import pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
from scipy.interpolate import make_interp_spline, BSpline, PchipInterpolator #interpolation
from scipy.optimize import brentq
from tkinter import *
from tkinter import ttk, filedialog, messagebox
from PIL import Image, ImageTk
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

DEBUG = 0
DEFAULT_VALVE = 'E88CC'
DEFAULT_VSUPPLY = 265
DEFAULT_Ra = 33000
DEFAULT_Rk = 470
DEFAULT_INPUTSIGNAL = 2000
DEFAULT_XMAX = 300
DEFAULT_YMAX = 10
DEFAULT_RL = 1000000
DEFAULT_CO = 22
#DEFAULT_CK = 1
DEFAULT_RG = 68000
#DEFAULT_CF = 0

# HELP START (same content as README.md)
HELP_TEXT = """\
LOADLINE PLOTTER - HELP
=======================


This is a loadline plotter based on ideas taken from Merlin's Blencowe and VTADIY ones. This is
totally free for you to use it. License is GPLv3.

It draws the anode curves of a triode with its load lines, finds the operating point of a common
cathode stage with cathode bias, and calculates gain, impedances, input capacitance, cutoff
frequencies and an estimate of second harmonic distortion.

Included valves: E88CC, ECC81, ECC82, ECC83, ECC85 (6AQ8), ECC99, 12AY7 and 12BH7A.

There are four versions of the ECC85:
 - ECC85-PHILIPS-1954: digitized from the 1954 datasheet.
 - ECC85-PHILIPS-1969: digitized from the 1969 datasheet, which has more current for the same
   voltages.
 - ECC85-MATSUSHITA: measured curves of a real Matsushita 6AQ8 (unit 1 of tube No. 2). Very
   similar to ECC85-PHILIPS-1954 (about 6 % more current), which confirms that one as a typical
   ECC85. Its mu (58.5) and ra (9.22 k) in valves_specs.csv were measured on the same unit (gm
   6.35 mA/V).
 - ECC85-EH: from the Electro-Harmonix 6AQ8EH datasheet (current production). It has less
   current and mu. mu and ra in valves_specs.csv were calculated from its curves, because the
   datasheet only has limits.

There are three versions of the 12BH7A. They agree at the typical operating point (250 V, -10.5
V), but differ up to 30 % at low plate voltage and near Vg = 0:
 - 12BH7A-TUNGSOL-1954: from the original Tung-Sol datasheet. Its curves start at about 1 mA.
 - 12BH7A-JJ: from the JJ Electronic datasheet (current production).
 - 12BH7A-EH: from the Electro-Harmonix datasheet (current production). Curves only up to 300 V.
   mu and ra in valves_specs.csv were calculated from its curves.

Capacitances of all three are from the Tung-Sol datasheet, because the others don't have them.

You can add your own.


REQUIREMENTS
============
I run this on GNU/Linux but you can run it on Windows as well.
 - python 3
 - tkinter (tk)
 - matplotlib
 - numpy
 - pandas
 - pillow
 - scipy

    pip install matplotlib numpy pandas pillow scipy

tkinter comes with Python on Windows. On Linux it may be a separate package (tk on Arch,
python3-tk on Debian and Ubuntu).


QUICK START
===========
Run it from the folder of the project, because it looks there for the csv files and the circuit
image:

    python allplotter.py

1. Choose the valve.
2. Type the values of your circuit: at least Vsupply (B+), Ra, Rk and Rl.
3. Press Enter, leave the field or press PLOT. The plot and the results are updated.

Use a dot for decimals: 0.47, not 0,47.


THE CIRCUIT
===========

The circuit is the image at the right of the window.

The resistor in light gray (grid to ground) is not part of the calculations.


PARAMETERS
==========

The fields in pink are the main ones. Those marked as mandatory can't be empty.

VALVE:
    Mandatory: yes
    What it is: Valve to use. Changing it also sets Xmax and Ymax to the defaults of that
      valve. The other values are kept.
Vsupply (B+), V:
    Mandatory: yes
    What it is: DC voltage at the top of Ra, measured to ground with the stage working. If
      there is a decoupling resistor before Ra, use the voltage after it.
Ra, ohms:
    Mandatory: yes
    What it is: Anode resistor.
Rk, ohms:
    Mandatory: yes
    What it is: Cathode resistor. It sets the bias. 0 means cathode connected to ground.
Xmax, V:
    Mandatory: yes
    What it is: Right end of the plot. It only changes the view.
Ymax, mA:
    Mandatory: yes
    What it is: Top of the plot. It only changes the view.
Ck, uF:
    Mandatory: no
    What it is: Cathode bypass capacitor. Empty or 0 means that there isn't one. See the
      note below.
Rl, ohms:
    Mandatory: yes
    What it is: Load after Co: usually the grid resistor or the volume pot of the next
      stage.
input signal, mVpp:
    Mandatory: no
    What it is: Input signal at the grid, peak to peak and in millivolts. 2000 is 2 Vpp, or
      0.71 Vrms. If it is empty, swing and 2HD are not shown.
Rg, ohms:
    Mandatory: no
    What it is: Grid stopper, in series with the grid. Only used for the high cutoff
      frequency. If the output impedance of the previous stage is high, add it here.
Co, nF:
    Mandatory: no
    What it is: Output coupling capacitor. Only used for the low cutoff frequency.
Cf, pF:
    Mandatory: no
    What it is: Extra capacitance between anode and grid. It is added to Cga.

About Ck: gain, impedances, swing and 2HD use Ck as an ideal capacitor, so any value above 0
gives the same result. Its value is only used to calculate Ck half boost.


Checkboxes
----------
Checkbox             What it does
------------------   ----------------------------------------------------------------
Cathode loadline     Shows the cathode line.
input signal swing   Calculates and shows the swing of the input signal, and its 2HD.
Show interpolation   Shows the grid curves calculated for both ends of the swing.


Buttons
-------
Button            What it does
---------------   --------------------------------------------------------------
PLOT              Updates the plot and the results.
CLEAR             Clears the plot. Values and results are kept.
EXPORT            Saves the plot and the results. See Exporting.
QUIT              Closes the program.
? (blue circle)   Opens the help: everything in this README, inside the program.


RESULTS
=======

The two result lines under the plot show each result in its own color, so they are easier to
find. If something is wrong, the first line shows the error in red.


Operating point (no signal)
---------------------------
Result            What it is
---------------   ------------------------------------------------------------------------------
Vak (Vq), V       Voltage between anode and cathode. It is the X axis of the plot.
Va to ground, V   Voltage between anode and ground. This is what you measure with a multimeter.
Iq, mA            Anode current.
Vgk, V            Grid voltage relative to the cathode (bias). The cathode is at the same
                  voltage, but positive, from ground.


Lines below the plot
--------------------
Result                     What it is
------------------------   ---------------------------------------------------------------------
Specs                      Datasheet values of the valve, from valves_specs.csv.
A                          Voltage gain at mid frequencies, as a ratio and in dB.
P                          Anode dissipation, in W. Compare it with Pmax.
anode output impedance     Output impedance at the anode, without Rl.
cathode output impedance   Impedance seen at the cathode. Only shown without Ck.
Total_Input_Capacitance    Capacitance seen at the grid. The Miller part is between parentheses.
2HD                        Estimated second harmonic distortion for the input signal. See
                           Limits.
Swing, anode to ground     Shown next to the input signal swing checkbox. Lowest and highest
                           anode voltage to ground with the input signal, and the difference in
                           Vpp. This is the output signal that goes through Co: the amplified
                           signal. Only with input signal swing checked and no Swing: message.
Vak                        Lowest and highest anode to cathode voltage, and the difference in
                           Vpp. These are the values on the X axis of the plot, because the
                           valve curves use Vak. With Ck it has the same Vpp as the anode to
                           ground swing; without Ck it is a bit bigger.
cathode (Vpp)              Only without Ck: the cathode swing. Anode to ground swing = Vak swing
                           - cathode swing. See the formula below.
Q: mu, ra                  mu and ra at the operating point. They are usually different from the
                           datasheet ones, which are for one specific current.
Cutoff: low (Co)           Low frequency where the output is 3 dB down (71 % of the voltage),
                           because of Co.
Cutoff: high (Rg)          High frequency where the output is 3 dB down, because of Rg and the
                           input capacitance.
Cutoff: Ck half boost      Frequency where Ck gives half of its gain boost, in dB. It is not a
                           -3 dB point: the drop is shown next to it.

Each cutoff frequency is calculated on its own. If two of them are close, the real one is worse.

When the mouse is over the plot, a label next to it shows the plate voltage and current of that
point, and dashed lines go from there to both axes. The same values are in red, next to the
checkboxes.


READING THE PLOT
================
Line                 What it is
------------------   ---------------------------------------------------------------------------
Black                Anode curves, one for each grid voltage.
Blue                 DC load line: every possible point for Vsupply, Ra and Rk.
Light blue, dashed   AC load line: the same for the signal, which also sees Rl.
Green                Cathode line: the points where Vgk = -Ia x Rk.
Red dot              Operating point (Q): where the DC load line and the cathode line meet.
Orange               Swing: the part of the AC load line used by the input signal.
Orange, dotted       From both ends of the swing to the X axis. The Vak of each end is written
                     next to the axis (the same values as Vak next to the input signal swing
                     checkbox).
Red, dashed          Maximum anode dissipation. Q should be below it.


EXPORTING
=========
Press EXPORT and choose a name. Two files are saved with that name:

File   What it has
----   ---------------------------------------------------------------------------------------
.png   The plot, with the lines that are visible at that moment.
.csv   The valve, the parameters and all the results, one for each line: name, value and unit.

 - The extension is added by the program. If any of the two files exists, it asks before
   replacing them.
 - If a parameter is not valid, nothing is saved.
 - Swing, output swing (anode to ground min, max and Vpp, Vak, cathode and Ia) and 2HD are only
   included if input signal swing is checked.
 - The csv follows the regional settings of your computer, so that a spreadsheet can open it
   directly: where decimals are written with a comma, it uses ; as separator and , for decimals.
   Otherwise, it uses , as separator and . for decimals.


WHAT CAN I USE IT FOR?
======================
The examples use the values that the program starts with: E88CC, B+ 265 V, Ra 33k, Rk 470, Rl
1M, Rg 68k, Co 22 nF and 2000 mVpp.

Check an existing circuit. Type its values and compare Va to ground with your multimeter. In the
example it should be about 96 V. If it is very different, look for a worn valve or a wrong
resistor.

Choose Rk. Change Rk and watch how Q moves over the blue line. With 1000 ohms instead of 470,
Vgk goes from -2.4 V to -3.8 V and Iq from 5.1 mA to 3.8 mA. A more negative Vgk accepts a
bigger signal.

Decide if you need Ck. Compare the results with Ck empty and with 100:

                          Without Ck   Ck = 100 uF
-----------------------   ----------   -----------
A                         19.4         27.5
anode output impedance    12.5k        4.2k
Total_Input_Capacitance   31 pF        43 pF

Without Ck there is less gain and usually less distortion.

Choose the value of Ck. Ck half boost should be well below the lowest frequency that you want to
amplify. In the example, 1 uF gives 403 Hz, in the middle of the audio band, and 100 uF gives 4
Hz.

See the effect of the next stage. Put its input resistance in Rl. With Ck = 100 and Rl going
from 1M to 47k, A goes from 27.5 to 25.4, and the low cutoff frequency from 7.2 Hz to 141 Hz, so
you would need a bigger Co.

Find the maximum input signal. Increase input signal until a Swing: message appears. In the
example, with Ck = 100, 4000 mVpp is fine and with 5000 the grid goes positive.

Check the bandwidth. Look at the cutoff frequencies. With Cf = 10 pF, the high cutoff goes from
73.9 kHz to 9.9 kHz.

Compare valves or circuits. Change VALVE: the rest of the circuit is kept. Use EXPORT for each
one, and compare the csv files in a spreadsheet.


MESSAGES
========
Message                              Meaning
----------------------------------   -----------------------------------------------------------
Error: ... is mandatory / must be    A field is empty or its value is not valid.
...
Error: no operating point within     Q is outside of the curves in the csv file. Values are not
the range of the valve curves        guessed there. Try another Rk, Ra or Vsupply.
Error: ... valves_data.csv /         The data of that valve is missing or wrong. See Adding
valves_specs.csv                     valves.
Nothing to export                    There is an error in the parameters. Fix it first.
Could not save                       The file is probably open in another program, or the folder
                                     is read only.
Swing: grid goes positive            The signal is bigger than the bias: the grid draws current
                                     and the signal clips.
Swing: valve cuts off                The signal takes the current to 0: the signal clips.
Swing: out of range of the valve     The signal goes outside of the curves in the csv file.
curves
(datasheet) after mu and ra          There aren't enough curves around Q, so datasheet values
                                     are used.


HOW IT IS CALCULATED
====================
Everything comes from the points in valves_data.csv. There isn't a mathematical model of the
valve: the program interpolates between the points that you read from the datasheet.


The curves
----------
- Each grid curve is read as Va as a function of Ia, and joined with a monotone cubic
  interpolation (PCHIP), which goes through every point and never makes waves between them.
- If two consecutive points have the same current (for example several points at 0 mA), only the
  last one is used.
- Curves end at different currents. Above its last point, each curve is extended with the triode
  law, where Va is linear with Ia^(2/3), up to 10 % above the highest current in the file. This
  extension is never used as data by itself: it only helps to interpolate its neighbours where
  it ends, so that there are no jumps.


Between the curves
------------------
For a grid voltage Vg and a current Ia, the program takes the Va of each curve at that Ia and
interpolates across Vg (also with PCHIP), because at constant Ia, Va is almost linear with Vg in
a triode. It is only done where at least two curves reach that Ia with real points and Vg is
between them. Outside of that the result is "out of range": values are never guessed beyond the
curves. Show interpolation draws the curves calculated in this way for both ends of the swing.


Operating point (Q)
-------------------
The X axis is the voltage between anode and cathode (Vak), so the DC load line includes Rk: Vak
= Vsupply - Ia·(Ra+Rk). The cathode line is Vgk = -Ia·Rk. Q is the current where the point of
the valve with Vgk = -Ia·Rk falls on the DC load line. The program tries 300 currents from 0 to
the end of the load line (or the top of the curves), finds where the difference changes sign and
refines it with Brent's method. Then:
- Vak (Vq) = Vsupply - Iq·(Ra+Rk)
- Vgk = -Iq·Rk
- Va to ground = Vak + Iq·Rk


Swing
-----
The input signal is a sine of input signal mVpp, so each peak is ±mVpp/2000 V. For each peak,
the program looks for the current where the valve meets the AC load line:
- Vgk(Ia) = Vgk at Q + peak - (Ia-Iq)·Rk. The last term is only used without Ck, because then
  the cathode follows the signal.
- Vak(Ia) = Vq - (Ia-Iq)·(Rac+Rk) without Ck, or Vq - (Ia-Iq)·Rac with Ck.
It is solved in the same way as Q, choosing the solution closest to Iq. The messages:
- grid goes positive: at the positive peak, Vgk would still be above 0 V where the valve meets
  the AC load line.
- valve cuts off: at the negative peak, the valve doesn't conduct anywhere on the AC load line.
- out of range of the valve curves: the solution would be outside of the curves.


mu and ra
---------
They are measured on the curves at Q, as small differences:
- mu = -dVa/dVg at constant Ia = Iq, with Vg from Vgk-0.1 V to Vgk+0.1 V.
- ra = dVa/dIa at constant Vg = Vgk, with Ia from 0.95·Iq to 1.05·Iq.
If one side is out of range, only the other side is used. If that is not possible either, or the
result is not positive, the datasheet values of valves_specs.csv are used and (datasheet) is
shown next to them.


Formulas
--------
Rac is Ra in parallel with Rl.

                           Without Ck                                  With Ck
------------------------   -----------------------------------------   ----------------------
DC load line               from (Vsupply, 0) to (0, Vsupply/(Ra+Rk))   the same
AC load line slope         -1/(Rac+Rk)                                 -1/Rac
A                          mu·Rac / (Rac+ra+Rk·(mu+1))                 mu·Rac / (Rac+ra)
Anode output impedance     Ra in parallel with (ra+Rk·(mu+1))          Ra in parallel with ra
Cathode output impedance   Rk in parallel with (Rac+ra)/(mu+1)         not shown

- A in dB = 20·log10(A)
- P = Vak·Iq
- Miller capacitance = (Cga+Cf)·(A+1)
- Total input capacitance = CgAEA + Miller capacitance
- 2HD, % = 100·|AB-BC| / (2·(AB+BC)). A, B and C are the Vak at the positive peak, at Q and at
  the negative peak: AB = B-A and BC = C-B. A perfectly linear valve gives AB = BC, so 0 %.
- Output swing. Each end of the swing has a Vak and an Ia. With Ck the cathode stays at Iq·Rk,
  so anode to ground = Vak + Iq·Rk, and its swing is the same as the Vak swing. Without Ck the
  cathode follows the signal: cathode = Ia·Rk, anode to ground = Vak + Ia·Rk. As Ia goes up when
  Vak goes down, anode to ground swing = Vak swing - Ia swing·Rk = Vak swing - cathode swing.
- Low cutoff = 1 / (2·pi·(anode output impedance+Rl)·Co)
- High cutoff = 1 / (2·pi·Rg·total input capacitance)
- Ck half boost = sqrt(1+Rk·(mu+1)/(Rac+ra)) / (2·pi·Rk·Ck) and its drop in dB is
  10·log10(1+Rk·(mu+1)/(Rac+ra)): half of the gain lost without Ck, in dB.
- Pmax line (red, dashed): Ia = 1000·Pmax/Va, from the Pmax line of valves_data.csv.


LIMITS
======
- Results are as good as the curves. Q and A are reliable. 2HD is only an order of magnitude,
  because it depends on very small differences between points: use it to tell 0.5 % from 5 %,
  not to choose between two similar circuits. It can even go down with a bigger signal.
- Curves are those of a typical valve. Yours may be different.
- It doesn't warn you if Q is above Pmax or VaMax: check it yourself.
- Grid current is not calculated.
- Only for triodes with a resistor as anode load: no transformers, pentodes or cathode
  followers.


ADDING VALVES
=============
All you need is to add the curves to valves_data.csv and one line to valves_specs.csv. Use the
same name in both files.

1. Curves, in valves_data.csv. One line for each grid voltage, with pairs of voltage (V) and
current (mA):

    #VALVE, GRIDCURVE, Xvalue, Yvalue, Xvalue2, Yvalue2, etc
    E88CC, 0, 0, 0, 25, 7, 50, 15
    E88CC, -1, 0, 0, 25, 0.7, 50, 5.5, 75, 13
    E88CC, -2, 25, 0, 50, 0.3, 75, 4, 100, 10.1, 125, 19
    ...
    E88CC, Pmax, 25, 60, 50, 30, 75, 20, 100, 15, 125, 12, 150, 10, 175, 8.571428571, 200, 7.5

 - At least 2 curves, with at least 2 points each. The more points, the better.
 - Voltage and current must go up along each curve. A curve can be split in several lines with
   the same name and grid voltage (for example, measured and extrapolated points): its points
   are sorted by voltage.
 - Start each curve at its last point with 0 mA.
 - Include the 0 V curve. Without it, there won't be results close to Vgk = 0.
 - Read the points carefully around the area where you will use the valve: that is what matters
   most for 2HD.
 - The Pmax line is optional and only for the plot. Current is 1000·Pmax/voltage. It needs at
   least 3 points.
 - Lines that start with # are ignored.

2. Specs, in valves_specs.csv:

    valve, Pmax, VaMax, mu, ra, Cga, CgAEA, DefaultXmax, DefaultYmax
    E88CC, 1.5, 220, 33, 2650, 1.4, 3.1, 300, 20

Column                     What it is
------------------------   ---------------------------------------------------------------------
Pmax                       Maximum anode dissipation, W
VaMax                      Maximum anode voltage, V
mu, ra                     Datasheet amplification factor and anode resistance (ohms). Only used
                           if the curves are not enough.
Cga                        Capacitance between grid and anode, pF
CgAEA                      Capacitance from grid to all except anode, pF
DefaultXmax, DefaultYmax   Size of the plot for this valve, V and mA


SUPPORT
=======
Want to help with the project? Please submit data for more valves or make a Patreon / Paypal
donation. Every dollar helps a lot! Thank you!

"""
# HELP END

class mclass:
    def __init__(self,  window):
        self.window = window
        self.fig = Figure(figsize=(11,8))
        self.ax = self.fig.add_subplot(111)

        # read valve specs and grid lines from csv
        self.read_valvedata()
        self.read_valvespecs()

        # build UI
        window.columnconfigure(0, weight=1)
        window.columnconfigure(1, weight=1)
        window.columnconfigure(2, weight=3)
        window.columnconfigure(3, weight=1)
        window.columnconfigure(4, weight=1)

        # title
        self.title = Label(window, text='andmarti Load Line Plotter', fg='#1C5AAC', font=('Courier New', 24, 'bold'))
        self.title.grid(row=0, column=0, columnspan=5, padx=10, sticky=N)

        # circuit
        io = Image.open('images/circuit.jpg')
        self.img = ImageTk.PhotoImage(io)
        self.circuit = Label(window, image=self.img)
        self.circuit.grid(row=6, column=2, rowspan=10, sticky=N)

        # plot
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.window)
        self.canvas.get_tk_widget().grid(row=1, column=4, rowspan=44, columnspan=3, sticky=W, padx=0, pady=0)
        self.canvas.mpl_connect('motion_notify_event', self.motion_hover)
        self.canvas.mpl_connect('figure_leave_event', self.hide_hover)

        # values next to the mouse. It is a label over the plot, so moving the mouse
        # doesn't redraw the plot, and it is not included in the exported image
        self.lbl_hover = Label(self.canvas.get_tk_widget(), font=('Courier New', 11, 'bold'), fg='red', bg='white',
                               justify=LEFT, borderwidth=1, relief='solid', padx=4, pady=2)
        # dashed lines from the mouse to both axes, also drawn over the plot
        self.hover_lines = [self.canvas.get_tk_widget().create_line(0, 0, 0, 0, fill='red', dash=(4, 4), state='hidden') for i in range(2)]
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7, alpha=0.5)
        self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center', labelpad=20)
        self.ax.set_xlabel('Va, V', fontsize=16, loc='center',  labelpad=20)

        # valve
        self.lbl_valve = Label(window, text="VALVE", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_valve.grid(row=1, column=0, sticky=W, padx=50, pady=5)
        self.str_valve = StringVar()
        self.str_valve.set(DEFAULT_VALVE)
        self.cmb_valve = ttk.Combobox(window, values=self.df['valve'].drop_duplicates().values.tolist(), textvariable=self.str_valve, font=('Courier New', 12), width=20, height=20)
        self.cmb_valve['state'] = 'readonly'
        self.cmb_valve.grid(row=1, column=1, columnspan=2, sticky=W, padx=5, pady=5)
        self.cmb_valve.bind('<<ComboboxSelected>>', self.valve_changed)

        # Vs
        self.lbl_supply = Label(window, text="Vsupply (B+), V", font=('Courier New', 12), background=self.window['bg'], width=20, anchor='w')
        self.lbl_supply.grid(row=2, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_supply = StringVar()
        self.str_supply.set(DEFAULT_VSUPPLY)
        self.etr_supply = Entry(window, textvariable=self.str_supply, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_supply.grid(row=2, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Ra = Label(window, text="Ra, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Ra.grid(row=3, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Ra = StringVar()
        self.str_Ra.set(DEFAULT_Ra)
        self.etr_Ra = Entry(window, textvariable=self.str_Ra, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Ra.grid(row=3, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Rk = Label(window, text="Rk, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Rk.grid(row=4, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Rk = StringVar()
        self.str_Rk.set(DEFAULT_Rk)
        self.etr_Rk = Entry(window, textvariable=self.str_Rk, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Rk.grid(row=4, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Vq = Label(window, text="Vak (Vq), V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vq.grid(row=5, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vq = StringVar()
        self.lbl_Vqval = Label(window, textvariable=self.str_Vq, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vqval.grid(row=5, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # anode to ground: what a multimeter reads
        self.lbl_Vag = Label(window, text="Va to ground, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vag.grid(row=6, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vag = StringVar()
        self.lbl_Vagval = Label(window, textvariable=self.str_Vag, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vagval.grid(row=6, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Iq = Label(window, text="Iq, mA", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Iq.grid(row=7, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Iq = StringVar()
        self.lbl_Iqval = Label(window, textvariable=self.str_Iq, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Iqval.grid(row=7, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Vgk = Label(window, text="Vgk, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vgk.grid(row=8, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vgk = StringVar()
        self.lbl_Vgkval = Label(window, textvariable=self.str_Vgk, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vgkval.grid(row=8, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Xmax = Label(window, text="Xmax, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Xmax.grid(row=9, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Xmax = StringVar()
        self.str_Xmax.set(DEFAULT_XMAX)
        self.etr_Xmax = Entry(window, textvariable=self.str_Xmax, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Xmax.grid(row=9, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Ymax = Label(window, text="Ymax, mA", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Ymax.grid(row=10, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Ymax = StringVar()
        self.str_Ymax.set(DEFAULT_YMAX)
        self.etr_Ymax = Entry(window, textvariable=self.str_Ymax, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Ymax.grid(row=10, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_ck = Label(window, text="Ck, uF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_ck.grid(row=11, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_ck = StringVar()
        #self.str_ck.set(DEFAULT_CK)
        self.etr_ck = Entry(window, textvariable=self.str_ck, font=('Courier New', 12), width=15)
        self.etr_ck.grid(row=11, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_rl = Label(window, text="Rl, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_rl.grid(row=12, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_rl = StringVar()
        self.str_rl.set(DEFAULT_RL)
        self.etr_rl = Entry(window, textvariable=self.str_rl, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_rl.grid(row=12, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # input signal
        self.lbl_inputsignal = Label(window, text="input signal, mVpp", font=('Courier New', 12), background=self.window['bg'], width=18)
        self.lbl_inputsignal.grid(row=13, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_inputsignal = StringVar()
        self.str_inputsignal.set(DEFAULT_INPUTSIGNAL)
        self.etr_inputsignal = Entry(window, textvariable=self.str_inputsignal, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_inputsignal.grid(row=13, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Rg
        self.lbl_rg = Label(window, text="Rg, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_rg.grid(row=14, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_rg = StringVar()
        self.str_rg.set(DEFAULT_RG)
        self.etr_rg = Entry(window, textvariable=self.str_rg, font=('Courier New', 12), width=15)
        self.etr_rg.grid(row=14, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Co
        self.lbl_co = Label(window, text="Co, nF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_co.grid(row=15, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_co = StringVar()
        self.str_co.set(DEFAULT_CO)
        self.etr_co = Entry(window, textvariable=self.str_co, font=('Courier New', 12), width=15)
        self.etr_co.grid(row=15, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Cf
        self.lbl_cf = Label(window, text="Cf, pF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_cf.grid(row=16, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_cf = StringVar()
        #self.str_cf.set(DEFAULT_CF)
        self.etr_cf = Entry(window, textvariable=self.str_cf, font=('Courier New', 12), width=15)
        self.etr_cf.grid(row=16, column=1, rowspan=1, sticky=W, padx=2, pady=5)


        # bottom frame
        fm = Frame(window)

        # cathode loadline check
        self.lbl_cathodeloadline = Label(fm, text="Cathode loadline", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_cathodeloadline.grid(row = 0, column = 0, pady=0, sticky='w')
        self.chk_cathodeloadline_var = IntVar()
        self.chk_cathodeloadline = Checkbutton(fm, variable=self.chk_cathodeloadline_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_cathodeloadline_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_cathodeloadline.select()
        self.chk_cathodeloadline.grid(row = 0, column = 1, columnspan=1, sticky='W')

        # input signal swing check
        self.lbl_input_signal_swing = Label(fm, text="input signal swing", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_input_signal_swing.grid(row = 1, column = 0, pady=0, sticky='w')
        self.chk_input_signal_swing_var = IntVar()
        self.chk_input_signal_swing = Checkbutton(fm, variable=self.chk_input_signal_swing_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_input_signal_swing_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_input_signal_swing.select()
        self.chk_input_signal_swing.grid(row = 1, column = 1, columnspan=1, sticky='W')

        # interpolation check
        self.lbl_showinterpolation = Label(fm, text="Show interpolation", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_showinterpolation.grid(row = 2, column = 0, pady=0, sticky='w')
        self.chk_showinterpolation_var = IntVar()
        self.chk_showinterpolation = Checkbutton(fm, variable=self.chk_showinterpolation_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_showinterpolation_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_showinterpolation.grid(row = 2, column = 1, columnspan=1, sticky='W')

        # valve specs label
        self.str_specs = StringVar()
        self.str_specs.set("Specs: ")
        self.lbl_specs = Label(fm, textvariable=self.str_specs, font=('Courier New', 12), background=self.window['bg'])
        self.lbl_specs.grid(row = 3, column = 0, columnspan=62, sticky='W')

        # calculations label
        self.str_calculations = StringVar()
        self.str_calculations.set("Calculations: ")
        self.lbl_calculations = self.colored_line(fm, self.str_calculations)
        self.lbl_calculations.grid(row = 4, column = 0, columnspan=62, sticky='W')

        # cutoff frequencies label
        self.str_cutoff = StringVar()
        self.lbl_cutoff = self.colored_line(fm, self.str_cutoff)
        self.lbl_cutoff.grid(row = 5, column = 0, columnspan=62, sticky='W')

        # cursor position
        # output swing, next to its checkbox
        self.str_swing = StringVar()
        self.lbl_swing = self.colored_line(fm, self.str_swing)
        self.lbl_swing.grid(row = 1, column = 2, columnspan=50, padx=40, sticky='W')

        self.txt_coordinates = Text(fm, bd=0, bg=window['bg'], fg='red', height=1, wrap="none", state="normal", font=('Courier New', 12), background=self.window['bg'])
        self.txt_coordinates.grid(row = 2, column = 2, columnspan=50, padx=40, sticky='W')
        self.txt_coordinates.config(highlightthickness = 0, borderwidth=0)
        self.txt_coordinates.config(state=DISABLED)

        fm.grid(row=45, column=0, padx=2, pady=0, columnspan=10, sticky='W')

        #BUTTONS
        fmbut = Frame(window)
        self.button_quit = Button(fmbut, text="QUIT", command=self.quit, font=('Courier New', 12))
        self.button_quit.grid(row=0, column=0, padx=10)
        self.button_start = Button(fmbut, text="PLOT", command=self.change_state, font=('Courier New', 12))
        self.button_start.grid(row=0, column=1, padx=10)
        self.button_clear = Button(fmbut, text="CLEAR", command=self.clear_chart, font=('Courier New', 12), state='normal')
        self.button_clear.grid(row=0, column=2, padx=10)
        self.but_export = Button(fmbut, text="EXPORT", command=self.export, font=('Courier New', 12))
        self.but_export.grid(row=0, column=3, padx=10)
        self.but_help = Canvas(fmbut, width=36, height=36, highlightthickness=0, cursor='hand2', background=self.window['bg'])
        self.but_help.create_oval(2, 2, 34, 34, fill='#1C5AAC', outline='')
        self.but_help.create_text(18, 18, text='?', fill='white', font=('Courier New', 18, 'bold'))
        self.but_help.bind('<Button-1>', self.show_help)
        self.but_help.grid(row=0, column=4, padx=10)
        self.help_window = None
        fmbut.grid(row=20, column=0, padx=50, pady=0, columnspan=5, sticky='W')

        # bind focus out events
        self.etr_Xmax.bind("<FocusOut>", self.parameters_changed)
        self.etr_Ra.bind("<FocusOut>", self.parameters_changed)
        self.etr_supply.bind("<FocusOut>", self.parameters_changed)
        self.etr_Rk.bind("<FocusOut>", self.parameters_changed)
        self.etr_Ymax.bind("<FocusOut>", self.parameters_changed)
        self.etr_rl.bind("<FocusOut>", self.parameters_changed)
        self.etr_ck.bind("<FocusOut>", self.parameters_changed)
        self.etr_inputsignal.bind("<FocusOut>", self.parameters_changed)
        self.etr_Xmax.bind("<Return>", self.parameters_changed)
        self.etr_Ra.bind("<Return>", self.parameters_changed)
        self.etr_supply.bind("<Return>", self.parameters_changed)
        self.etr_Rk.bind("<Return>", self.parameters_changed)
        self.etr_Ymax.bind("<Return>", self.parameters_changed)
        self.etr_rl.bind("<Return>", self.parameters_changed)
        self.etr_ck.bind("<Return>", self.parameters_changed)
        self.etr_inputsignal.bind("<Return>", self.parameters_changed)
        self.etr_co.bind("<FocusOut>", self.parameters_changed)
        self.etr_cf.bind("<FocusOut>", self.parameters_changed)
        self.etr_rg.bind("<FocusOut>", self.parameters_changed)
        self.etr_co.bind("<Return>", self.parameters_changed)
        self.etr_cf.bind("<Return>", self.parameters_changed)
        self.etr_rg.bind("<Return>", self.parameters_changed)
        #end of ui

        self.sechd = NONE
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        self.results = []

        # Read XMAX and YMAX from specs
        #self.updateMaxXY()

        self.valve_changed(None)
        #self.cmb_valve.focus_set()
        self.etr_supply.icursor(len(self.str_supply.get()))
        self.etr_supply.focus_set()

    def parameters_changed(self, event):
        self.change_state()

    def valve_changed(self, event):
        error = self.check_valve(self.str_valve.get())
        if error != '':
            self.str_specs.set('Specs: ')
            self.show_error(error)
            return
        self.updateMaxXY()
        self.change_state()
        valve = self.str_valve.get()
        d=self.specs.loc[self.specs['valve']  == valve ]
        self.str_specs.set("Specs: mu: %s, ra: %s ohms, VaMax: %s V, Cga: %s pF, Cg to all but anode: %s pF, Pmax: %s W" % (
            d['mu'].iloc[0],
            d['ra'].iloc[0],
            d['VaMax'].iloc[0],
            d['Cga'].iloc[0],
            d['CgAEA'].iloc[0],
            d['Pmax'].iloc[0]
            ))

    # upodate xmax and ymax from valve specs
    def updateMaxXY(self):
        valve = self.str_valve.get()
        d=self.specs.loc[self.specs['valve']  == valve ]
        DEFAULT_XMAX = d['DefaultXmax'].iloc[0]
        DEFAULT_YMAX = d['DefaultYmax'].iloc[0]
        self.ax.set_ylim(0, d['DefaultYmax'].iloc[0])
        self.ax.set_xlim(0, d['DefaultXmax'].iloc[0])
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        #  self.ax.xaxis.set_ticks(np.arange(0, float(self.etr_Xmax.get()), float(self.etr_Xmax.get())/5), fontsize=20, visible=True)
        self.str_Ymax.set(DEFAULT_YMAX)
        self.str_Xmax.set(DEFAULT_XMAX)

    def clear_chart(self):
        self.ax.clear() # clear previous plot !!!!
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center', labelpad=20)
        self.ax.set_xlabel('Va, V', fontsize=16, loc='center',  labelpad=20)
        self.fig.canvas.draw()
        self.fig.canvas.flush_events()

    # save the plot (.png) and the parameters and results (.csv), with the same name
    def export(self):
        # a value could have been typed without pressing Enter, or the plot could be cleared
        self.change_state()
        if len(self.results) == 0:
            messagebox.showerror('Export', 'Nothing to export. ' + self.str_calculations.get())
            return

        # both files are checked below, so the dialog doesn't ask to overwrite
        name = filedialog.asksaveasfilename(title='Export plot (.png) and results (.csv)', initialfile=self.str_valve.get(),
                                            filetypes=[('PNG and CSV', '*.png')], confirmoverwrite=False)
        if not name: return
        base, ext = os.path.splitext(name)
        if ext.lower() not in ('.png', '.csv'): base = name
        files = [base + '.png', base + '.csv']

        existing = [f for f in files if os.path.exists(f)]
        if existing and not messagebox.askyesno('Export', 'Replace existing files?\n\n' + '\n'.join(existing)): return
        try:
            self.export_csv(files[1])
            self.fig.savefig(files[0], format='png', dpi=150)
        except OSError as e:
            messagebox.showerror('Export', 'Could not save. Is the file open in another program?\n\n%s' % e)
            return
        messagebox.showinfo('Export', 'Saved:\n\n' + '\n'.join(files))

    # spreadsheets expect ; as separator where the decimal point is a comma
    def get_decimal_point(self):
        previous = locale.setlocale(locale.LC_NUMERIC)
        try:
            locale.setlocale(locale.LC_NUMERIC, '')
            return locale.localeconv()['decimal_point']
        except locale.Error:
            return '.'
        finally:
            locale.setlocale(locale.LC_NUMERIC, previous)

    def export_csv(self, filename):
        # parameters, as they were typed
        rows = [('Valve', self.str_valve.get(), '')]
        for name, var, unit in (('Vsupply (B+)', self.str_supply, 'V'), ('Ra', self.str_Ra, 'ohms'), ('Rk', self.str_Rk, 'ohms'),
                                ('Ck', self.str_ck, 'uF'), ('Rl', self.str_rl, 'ohms'), ('Input signal', self.str_inputsignal, 'mVpp'),
                                ('Rg', self.str_rg, 'ohms'), ('Co', self.str_co, 'nF'), ('Cf', self.str_cf, 'pF')):
            rows.append((name, var.get().strip(), unit))
        rows += self.results

        comma = self.get_decimal_point() == ','
        with open(filename, 'w', newline='', encoding='utf-8') as f:
            w = csv.writer(f, delimiter=';' if comma else ',')
            w.writerow(('name', 'value', 'unit'))
            for name, value, unit in rows:
                if comma and self.can_convert_to_float(value): value = value.replace('.', ',')
                w.writerow((name, value, unit))

    def chk_showinterpolation_click(self):
        self.change_state()

    def chk_cathodeloadline_click(self):
        self.change_state()

    def chk_input_signal_swing_click(self):
        if self.chk_input_signal_swing_var.get() == 0:
           self.etr_inputsignal.config({"background": "white"})
        else:
           self.etr_inputsignal.config({"background": "misty rose"})
        self.change_state()

    def quit(self):
        self.window.destroy()

    def read_valvespecs(self):
        df = pd.read_csv('valves_specs.csv', comment='#', sep=',',  engine='python', skipinitialspace=True)
        #if DEBUG: print(df)
        df['valve'] = df['valve'].str.strip()
        self.specs = df

    def read_valvedata(self):
        pd.set_option('display.float_format', '{:20,.20f}'.format)
        pd.set_option('display.max_rows', None)
        pd.set_option('display.max_columns', None)
        #pd.set_option('display.width', None)
        #pd.set_option('display.max_colwidth', None)

        df = pd.read_csv('valves_data.csv', comment='#', sep='\r\n', names=['entire'], engine='python')
        df[['valve', 'curve', 'values']] = df['entire'].str.split(',', n=2, expand=True)
        df = df.drop(['entire'], axis=1)
        df['valve'] = df['valve'].str.strip()
        df['curve'] = df['curve'].str.strip()

        df['values'] = df['values'].apply(np.fromstring, sep=',')
        # a missing value at the end of a line is reported when the valve is selected
        df['values'] = df['values'].apply(lambda v: np.append(v, np.nan) if len(v) % 2 else v)

        df = (df
          .assign(x=df['values'].str[::2], y=df['values'].str[1::2])
          .drop(columns='values')
          .explode(['x', 'y'])
        )
        df["x"] = pd.to_numeric(df["x"])
        df["y"] = pd.to_numeric(df["y"])

        self.df = df.reset_index(drop=True)
        self.curves = {}
        #if DEBUG: print(df)

    # ---- valve model: everything is calculated from the points in valves_data.csv ----

    # returns an error message, or an empty string if valve data in both csv files is usable
    def check_valve(self, valve):
        if len(self.specs.loc[self.specs['valve'] == valve]) == 0:
            return '%s is not in valves_specs.csv' % valve
        try:
            if len(self.get_curves(valve)) < 2: return '%s needs at least 2 grid curves in valves_data.csv' % valve
        except ValueError as e:
            return '%s in valves_data.csv: %s' % (valve, e)
        return ''

    # grid curves of a valve, as Va = f(Ia) functions: {Vg: (function, min Ia, max Ia)}
    def get_curves(self, valve):
        if valve not in self.curves:
            curves = {}
            da = self.df.loc[(self.df['valve'] == valve) & (self.df['curve'] != 'Pmax')]
            top = da['y'].max() * 1.1
            for name, g in da.groupby('curve'):
                x = g['x'].to_numpy(dtype=float)
                y = g['y'].to_numpy(dtype=float)
                # a curve can be split in several lines (e.g. measured and extrapolated points):
                # sort its points by voltage
                order = np.argsort(x, kind='stable')
                x = x[order]
                y = y[order]
                # if Ia is the same in consecutive points (e.g. 0 mA), keep the last one
                keep = np.append(np.diff(y) != 0, True)
                x = x[keep]
                y = y[keep]
                if not (np.isfinite(x).all() and np.isfinite(y).all()): raise ValueError('curve %s has an incomplete point' % name)
                if len(x) < 2: raise ValueError('curve %s needs at least 2 points' % name)
                if (np.diff(x) <= 0).any() or (np.diff(y) <= 0).any(): raise ValueError('curve %s must go up in V and mA' % name)
                ia_min = y[0]
                ia_max = y[-1]
                # Curves end at different Ia. Each one is extended above its last point with the
                # triode law (Va is linear with Ia^(2/3)), so that neighbour curves are not
                # disturbed where it ends. The extension is never used as valid data by itself
                k = (x[-1] - x[-2]) / (y[-1]**(2/3) - y[-2]**(2/3))
                u = np.linspace(ia_max**(2/3), top**(2/3), 9)[1:]
                f = PchipInterpolator(np.append(y, u**1.5), np.append(x, x[-1] + k*(u - ia_max**(2/3))), extrapolate=False)
                curves[float(name)] = (f, ia_min, ia_max)
            self.curves[valve] = dict(sorted(curves.items()))
        return self.curves[valve]

    # highest Ia in the curves of a valve
    def get_ia_max(self, valve):
        return max(ia_max for f, ia_min, ia_max in self.get_curves(valve).values())

    # Va for a given Vg and Ia. At constant Ia, Va is almost linear with Vg in a triode,
    # so this is the best direction to interpolate between curves.
    # Returns NaN out of the range of the curves
    def table_va(self, vg, ia):
        vgs = []
        vas = []
        valid = []
        for name, (f, ia_min, ia_max) in self.get_curves(self.str_valve.get()).items():
            if ia < ia_min: continue
            vgs.append(name)
            vas.append(float(f(ia)))
            if ia <= ia_max: valid.append(name)
        if len(valid) < 2 or not (valid[0] - 1e-9 <= vg <= valid[-1] + 1e-9): return math.nan
        return float(PchipInterpolator(vgs, vas)(min(max(vg, valid[0]), valid[-1])))

    # Ia where the valve meets a load line. vg and va are functions of Ia.
    # If there is more than one, returns the closest to near. None if there isn't any
    def solve_ia(self, vg, va, ia_max, near=0):
        diff = lambda ia: self.table_va(vg(ia), ia) - va(ia)
        ias = np.linspace(0, ia_max, 300)
        d = [diff(ia) for ia in ias]
        res = []
        for k in range(len(ias) - 1):
            if math.isfinite(d[k]) and math.isfinite(d[k+1]) and d[k] < 0 <= d[k+1]:
                res.append(brentq(diff, ias[k], ias[k+1]))
        return min(res, key=lambda ia: abs(ia - near)) if res else None

    # mu and ra at the operating point. Datasheet values if curves are not enough
    def calculate_mu_ra(self):
        slope = lambda f, a, b: (f(b) - f(a)) / (b - a)
        mu = ra = math.nan
        va = lambda vg: self.table_va(vg, self.iq)
        for a, b in ((-0.1, 0.1), (-0.1, 0), (0, 0.1)):
            if not math.isfinite(mu): mu = -slope(va, self.vgk + a, self.vgk + b)
        va = lambda ia: self.table_va(self.vgk, ia)
        for a, b in ((0.95, 1.05), (0.95, 1), (1, 1.05)):
            if not math.isfinite(ra): ra = slope(va, self.iq * a, self.iq * b) * 1000
        self.mu_ra_note = ''
        if not (math.isfinite(mu) and math.isfinite(ra) and mu > 0 and ra > 0):
            d = self.specs.loc[self.specs['valve'] == self.str_valve.get()]
            mu = float(d['mu'].iloc[0])
            ra = float(d['ra'].iloc[0])
            self.mu_ra_note = ' (datasheet)'
        self.mu = mu
        self.ra = ra

    # Ck is considered an ideal bypass capacitor
    def has_ck(self):
        return self.etr_ck.get().strip() != '' and float(self.etr_ck.get()) > 0

    def motion_hover(self, event):
        if event.inaxes is not None:
            self.txt_coordinates.config(state=NORMAL)
            x = format(event.xdata, '.2f')
            y = format(event.ydata, '.2f')
            self.txt_coordinates.delete('1.0', END)
            self.txt_coordinates.insert(END, "(%s V, %s mA)" % (x, y))
            self.txt_coordinates.config(state=DISABLED)

            self.lbl_hover.config(text='Vak: %.1f V\nIa:  %.2f mA' % (event.xdata, event.ydata))
            # to the upper right of the mouse, or to the other side if it doesn't fit
            plot = self.canvas.get_tk_widget()
            width = self.lbl_hover.winfo_reqwidth()
            height = self.lbl_hover.winfo_reqheight()
            left = event.guiEvent.x + 14
            top = event.guiEvent.y - height - 10
            if left + width > plot.winfo_width(): left = event.guiEvent.x - width - 14
            if top < 0: top = event.guiEvent.y + 18
            self.lbl_hover.place(x=left, y=top)

            # in matplotlib y = 0 is at the bottom, in tkinter it is at the top
            x = event.x
            y = self.fig.bbox.height - event.y
            x_axis = self.fig.bbox.height - self.ax.bbox.y0
            y_axis = self.ax.bbox.x0
            for line, coords in zip(self.hover_lines, ((x, y, x, x_axis), (x, y, y_axis, y))):
                plot.coords(line, *coords)
                plot.itemconfigure(line, state='normal')
                plot.tag_raise(line)
        else:
            self.hide_hover()

    def hide_hover(self, event=None):
        self.lbl_hover.place_forget()
        for line in self.hover_lines: self.canvas.get_tk_widget().itemconfigure(line, state='hidden')

    # returns an error message, or an empty string if every parameter is valid
    def check_parameters(self):
        # name, entry, mandatory, zero allowed
        checks = [
            ('Vsupply', self.etr_supply, True, False),
            ('Ra', self.etr_Ra, True, False),
            ('Rk', self.etr_Rk, True, True),
            ('Xmax', self.etr_Xmax, True, False),
            ('Ymax', self.etr_Ymax, True, False),
            ('Rl', self.etr_rl, True, False),
            ('Ck', self.etr_ck, False, True),
            ('input signal', self.etr_inputsignal, False, False),
            ('Cf', self.etr_cf, False, True),
            ('Rg', self.etr_rg, False, True),
            ('Co', self.etr_co, False, False),
        ]
        for name, entry, mandatory, zero_allowed in checks:
            value = entry.get().strip()
            if value == '':
                if mandatory: return '%s is mandatory' % name
                continue
            if self.can_convert_to_float(value) == False or not math.isfinite(float(value)):
                return '%s must be a number' % name
            if float(value) < 0 or (float(value) == 0 and not zero_allowed):
                return '%s must be %s 0' % (name, 'at least' if zero_allowed else 'greater than')
        return ''

    # show an error and remove results that no longer match the parameters
    # help window: the content of README.md
    def show_help(self, event=None):
        if self.help_window and self.help_window.winfo_exists():
            self.help_window.lift()
            return
        self.help_window = Toplevel(self.window)
        self.help_window.title("Help - Loadline plotter")
        self.help_window.transient(self.window)
        Button(self.help_window, text="CLOSE", command=self.help_window.destroy, font=('Courier New', 12)).pack(side=BOTTOM, pady=10)
        txt = Text(self.help_window, font=('Courier New', 12), width=100, height=34, padx=15, pady=15, wrap='none')
        bar = Scrollbar(self.help_window, command=txt.yview)
        bar.pack(side=RIGHT, fill=Y)
        txt.config(yscrollcommand=bar.set)
        txt.pack(side=LEFT, fill=BOTH, expand=True)
        txt.insert('1.0', HELP_TEXT)
        # titles: lines underlined with = or -
        txt.tag_config('title', font=('Courier New', 12, 'bold'), foreground='#1C5AAC')
        lines = HELP_TEXT.split('\n')
        for n in range(len(lines) - 1):
            under = lines[n + 1]
            if lines[n] and len(under) == len(lines[n]) and under.strip('=-') == '' and len(set(under)) == 1:
                txt.tag_add('title', '%d.0' % (n + 1), '%d.end' % (n + 2))
        txt.config(state=DISABLED)
        txt.bind('<Button-1>', lambda e: txt.focus_set())

    # colors of each result in the two result lines. Each key starts a part that goes until the next key.
    RESULT_COLORS = [
        ('Swing, anode to ground: ', '#6b3a1e'),   # output swing
        ('Vak: ', '#6b3a1e'),
        ('cathode: ', '#6b3a1e'),
        ('Swing: ', '#6b3a1e'),                    # swing messages
        ('A: ', '#007000'),                        # gain
        ('P: ', '#c05800'),                        # dissipation
        ('anode output impedance: ', '#0038d0'),
        ('cathode output impedance: ', '#8000c0'),
        ('Total_Input_Capacitance: ', '#007878'),
        ('2HD: ', '#c00060'),
        ('mu: ', '#8a6d00'),
        ('ra: ', '#b03030'),
        ('low (Co): ', '#4848a8'),                 # cutoff frequencies
        ('high (Rg): ', '#4848a8'),
        ('Ck half boost: ', '#4848a8'),
    ]

    # one line of text where each result has its own color. Red if it is an error.
    def colored_line(self, parent, var):
        txt = Text(parent, bd=0, height=1, wrap='none', font=('Courier New', 12), fg='green',
                   background=self.window['bg'], highlightthickness=0, cursor='arrow')
        for i, (key, color) in enumerate(self.RESULT_COLORS): txt.tag_config('c%d' % i, foreground=color)
        txt.tag_config('error', foreground='red')
        txt.tag_config('plain', foreground='black')
        var.trace_add('write', lambda *args: self.paint_line(txt, var.get()))
        self.paint_line(txt, var.get())
        return txt

    def paint_line(self, txt, text):
        # if the line is wider than the screen it goes on in a second line: a wider window would be
        # cut on the left
        chars = max(40, (self.window.winfo_screenwidth() - 40) // max(1, tkfont.Font(font=txt.cget('font')).measure('0')))
        lines = textwrap.wrap(text, chars, break_long_words=False) or ['']
        txt.config(state=NORMAL, width=max(min(len(text), chars), 1), height=len(lines), wrap='word')
        txt.delete('1.0', END)
        if txt.cget('fg') == 'red':
            txt.insert(END, text, 'error')
        else:
            keys = '|'.join(re.escape(k) for k, c in self.RESULT_COLORS)
            starts = [(m.start(1), m.group(1)) for m in re.finditer(r'(?:^|, |\| |\(|Q: |Cutoff: )(' + keys + ')', text)]
            pos = 0
            for n, (start, key) in enumerate(starts):
                txt.insert(END, text[pos:start], 'plain')
                end = starts[n + 1][0] if n + 1 < len(starts) else len(text)
                part = text[start:end]
                cut = max(part.rfind(', '), part.rfind(' | ')) if n + 1 < len(starts) else -1
                if cut <= 0: cut = len(part)
                i = [k for k, c in self.RESULT_COLORS].index(key)
                txt.insert(END, part[:cut], 'c%d' % i)
                pos = start + cut
            txt.insert(END, text[pos:], 'plain')
        txt.config(state=DISABLED)

    def show_error(self, message):
        self.clear_chart()
        self.str_Vq.set('')
        self.str_Vag.set('')
        self.str_Iq.set('')
        self.str_Vgk.set('')
        self.str_cutoff.set('')
        self.str_swing.set('')
        self.lbl_calculations.config(fg='red')
        self.str_calculations.set('Error: ' + message)

    # function to plot loadline or refresh plot.
    # Drawing processes pending events (e.g. FocusOut when a window opens). If one of them asks for
    # another refresh while this one runs, it is done after it, never inside it: two refreshes at
    # the same time would draw everything twice (repeated legend).
    def change_state(self):
        if getattr(self, 'refreshing', False):
            self.refresh_again = True
            return
        self.refreshing = True
        try:
            self.refresh_again = True
            while self.refresh_again:
                self.refresh_again = False
                self.refresh_plot()
        finally:
            self.refreshing = False

    def refresh_plot(self):
        self.str_swing.set('')
        # forget results from previous plot
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        self.sechd = NONE
        self.results = []

        # check values are valid
        error = self.check_valve(self.str_valve.get())
        if error == '': error = self.check_parameters()
        if error != '':
            self.show_error(error)
            return
        self.lbl_calculations.config(fg='green')

        self.clear_chart()

        ymax = float(self.str_Ymax.get())
        xmax = float(self.str_Xmax.get())
        self.fig.canvas.draw()
        self.fig.canvas.flush_events()

        # select valve
        valve = self.str_valve.get()

        # setup plot
        self.ax.set_title(valve, fontsize=24, pad=30, weight='bold')
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        #self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center')
        #self.ax.set_xlabel('Va, V', fontsize=16, loc='center')

        # operating point: the DC load line includes Ra and Rk, because X axis is anode to cathode voltage
        Vs = float(self.str_supply.get())
        Ra = float(self.str_Ra.get())
        Rk = float(self.str_Rk.get())
        Rl = float(self.str_rl.get())
        ia_max = self.get_ia_max(valve)
        iq = self.solve_ia(lambda ia: -ia*Rk/1000, lambda ia: Vs - ia*(Ra+Rk)/1000, min(ia_max, Vs*1000/(Ra+Rk)))
        if iq is None or iq <= 0:
            self.show_error('no operating point within the range of the valve curves')
            return
        self.iq = iq
        self.vq = Vs - iq*(Ra+Rk)/1000
        self.vgk = 0.0 - iq*Rk/1000
        self.str_Vq.set(format(self.vq, ".2f"))
        self.str_Vag.set(format(self.vq - self.vgk, ".2f"))
        self.str_Iq.set(format(self.iq, ".2f"))
        self.str_Vgk.set(format(self.vgk, ".2f"))
        self.calculate_mu_ra()

        # plot cathode line
        if self.chk_cathodeloadline_var.get() == 1:
            ias = np.linspace(0, ia_max, 300)
            self.ax.plot([self.table_va(-ia*Rk/1000, ia) for ia in ias], ias, '-', color='green', linewidth=1)

        # get input signal swing values
        if self.chk_input_signal_swing_var.get() == 1:
            self.input_swing()

        # plot grid lines using existent points and interpolation
        self.ax.set_ylim(0, ymax)
        self.ax.set_xlim(0, xmax)
        for name, (f, curve_min, curve_max) in self.get_curves(valve).items():
            ynew = np.linspace(curve_min, curve_max, 1000)
            xnew = f(ynew)
            self.ax.plot(xnew, ynew, '-', color='black', linewidth=1)

            # annotate grid curves where they leave the visible area
            visible = np.flatnonzero((xnew <= xmax) & (ynew <= ymax))
            if len(visible) == 0: continue
            label = 'Vg = 0V' if name == 0 else '%gV' % name
            self.ax.annotate(label, xy=(xnew[visible[-1]], ynew[visible[-1]]), rotation=0, fontweight='bold')

        # plot Pmax using points
        df = self.df
        da=df.loc[(df['curve'] == 'Pmax') & (df['valve']  == valve), ['valve','curve','x','y'] ].dropna()
        x_positive = da['x']
        y_positive = da['y']
        pmax=self.specs.loc[self.specs['valve']  == valve ]['Pmax'].iloc[0]
        # Pmax points are optional
        if len(da) >= 3:
            # try interpolation
            xnew = np.linspace(x_positive.min(), x_positive.max(), 300)
            spl = make_interp_spline(x_positive, y_positive, k=2)  # type: BSpline
            ynew = spl(xnew)
            # add Pmax legend
            self.ax.plot(xnew, ynew, 'r--', linewidth=1, label='Pmax = %sW' % str(pmax) )

        # plot DC loadline
        self.ax.plot([Vs, 0], [0, Vs*1000/(Ra+Rk)], '-', color='blue', linewidth=2, label='DC load line')

        # plot AC loadline: goes through the operating point, with Ra in parallel with Rl
        rac = self.ac_load()
        self.ax.plot([self.vq + self.iq*rac/1000, 0], [0, self.iq + self.vq*1000/rac], '--', color='deepskyblue', linewidth=1.2, label='AC load line')

        # plot input signal swing
        if self.swingl != NONE and self.swingr != NONE and self.chk_input_signal_swing_var.get() == 1:
            self.ax.plot([self.swingl[2], self.swingr[2]], [self.swingl[1], self.swingr[1]], '-', color='orange', linewidth=2.7)
            # vertical lines from both ends of the swing to the X axis, with their anode voltage (Vak)
            left, right = sorted((self.swingl, self.swingr), key=lambda end: end[2])
            for end, side in ((left, -1), (right, 1)):
                self.ax.plot([end[2], end[2]], [0, end[1]], ':', color='darkorange', linewidth=1.5)
                self.ax.annotate('%.1f V' % end[2], xy=(end[2], 0), xytext=(4 * side, 4), textcoords='offset points',
                                 ha='left' if side > 0 else 'right', va='bottom', fontsize=10, fontweight='bold',
                                 color='darkorange', bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='darkorange', lw=0.8))

        # plot quiscient at the end
        self.ax.plot(self.vq, self.iq, 'ro', markersize=6)

        self.ax.legend(loc='upper left')
        self.canvas.draw()

        # results to export
        self.results = [
            ('Vak (Vq)', '%.2f' % self.vq, 'V'),
            ('Va to ground', '%.2f' % (self.vq - self.vgk), 'V'),
            ('Iq', '%.2f' % self.iq, 'mA'),
            ('Vgk', '%.2f' % self.vgk, 'V'),
            ('mu at Q' + self.mu_ra_note, '%.1f' % self.mu, ''),
            ('ra at Q' + self.mu_ra_note, '%d' % self.ra, 'ohms'),
        ]

        # calculate_gain_impedance
        self.calculate_gain_impedance()

        # calculate and show 2HD
        self.calculate_2hd()
        if self.sechd != NONE:
            sechd = '<0.1' if self.sechd < 0.1 else '~%.1f' % self.sechd
            self.str_calculations.set(self.str_calculations.get() + ', 2HD: %s %% (table estimate)' % sechd)
            for name, end in (('Swing, positive peak', self.swingl), ('Swing, negative peak', self.swingr)):
                self.results.append((name + ', Vgk', '%.2f' % end[0], 'V'))
                self.results.append((name + ', Ia', '%.2f' % end[1], 'mA'))
                self.results.append((name + ', Vak', '%.2f' % end[2], 'V'))
            self.results.append(('2HD (table estimate)', '%.1f' % self.sechd, '%'))
        elif self.swing_msg != '':
            self.str_calculations.set(self.str_calculations.get() + ', ' + self.swing_msg)
            self.results.append(('Swing', self.swing_msg.replace('Swing: ', ''), ''))
        self.show_output_swing()

    # output swing: anode to ground (the signal that goes out through Co) and anode to cathode (Vak).
    # With Ck the cathode stays at Iq*Rk, so both are equal. Without Ck the cathode follows Ia*Rk,
    # so the anode to ground swing is the Vak swing minus the cathode swing.
    def show_output_swing(self):
        if self.swingl == NONE or self.swingr == NONE: return
        Rk = float(self.str_Rk.get())
        if self.has_ck(): vk = lambda ia: self.iq * Rk / 1000
        else: vk = lambda ia: ia * Rk / 1000
        va = sorted(end[2] + vk(end[1]) for end in (self.swingl, self.swingr))
        vak = sorted(end[2] for end in (self.swingl, self.swingr))
        ia = sorted(end[1] for end in (self.swingl, self.swingr))
        # the X axis of the plot is Vak, so its values are shown too
        text = 'Swing, anode to ground: %.1f to %.1f V (%.1f Vpp), Vak: %.1f to %.1f V (%.1f Vpp)' % (
            va[0], va[1], va[1] - va[0], vak[0], vak[1], vak[1] - vak[0])
        if not self.has_ck() and Rk > 0:
            text += ', cathode: %.1f Vpp' % ((ia[1] - ia[0]) * Rk / 1000)
        self.str_swing.set(text)
        self.results.append(('Output swing, anode to ground, min', '%.2f' % va[0], 'V'))
        self.results.append(('Output swing, anode to ground, max', '%.2f' % va[1], 'V'))
        self.results.append(('Output swing, anode to ground', '%.2f' % (va[1] - va[0]), 'Vpp'))
        self.results.append(('Output swing, Vak, min', '%.2f' % vak[0], 'V'))
        self.results.append(('Output swing, Vak, max', '%.2f' % vak[1], 'V'))
        self.results.append(('Output swing, Vak', '%.2f' % (vak[1] - vak[0]), 'Vpp'))
        self.results.append(('Output swing, cathode', '%.2f' % ((vk(ia[1]) - vk(ia[0])) if Rk > 0 else 0), 'Vpp'))
        self.results.append(('Output swing, Ia', '%.3f' % (ia[1] - ia[0]), 'mApp'))

    # AC load seen between anode and cathode, ohms. Rk is included if it is not bypassed
    def ac_load(self):
        Ra = float(self.str_Ra.get())
        Rl = float(self.str_rl.get())
        Rk = 0 if self.has_ck() else float(self.str_Rk.get())
        return Ra*Rl/(Ra+Rl) + Rk

    # ends of the swing: [Vgk, Ia, Va]
    def input_swing(self):
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        inputVpp = self.str_inputsignal.get()
        if len(inputVpp.strip()) == 0: return
        rac = self.ac_load()
        # without Ck, cathode voltage follows the signal and reduces Vgk
        Rk = 0 if self.has_ck() else float(self.str_Rk.get())
        ia_max = min(self.get_ia_max(self.str_valve.get()), self.iq + self.vq*1000/rac)
        ends = []
        for vin in (float(inputVpp)/2000, -float(inputVpp)/2000):
            vg = lambda ia: self.vgk + vin - (ia - self.iq)*Rk/1000
            va = lambda ia: self.vq - (ia - self.iq)*rac/1000
            # positive grid: Vgk would still be above 0 at the Ia where the valve meets the load line
            if vin > 0 and self.vgk + vin > 0:
                ia0 = self.iq + (self.vgk + vin)*1000/Rk if Rk > 0 else math.inf
                if ia0 > ia_max or not self.table_va(0, ia0) <= va(ia0):
                    self.swing_msg = 'Swing: grid goes positive'
                    return
            ia = self.solve_ia(vg, va, ia_max, self.iq)
            if ia is None:
                if self.table_va(vg(0), 0) >= va(0):
                    self.swing_msg = 'Swing: valve cuts off'
                else:
                    self.swing_msg = 'Swing: out of range of the valve curves'
                return
            ends.append([vg(ia), ia, va(ia)])

        if self.chk_showinterpolation_var.get() == 1:
            for end in ends:
                ias = np.linspace(0, ia_max, 300)
                self.ax.plot([self.table_va(end[0], ia) for ia in ias], ias, '-', color='green', linewidth=1)
        self.swingl, self.swingr = ends

    def can_convert_to_float(self, string):
        try:
            result = float(string)
            return True
        except ValueError:
            return False

    def calculate_2hd(self):
        self.sechd = NONE
        if len(self.str_Vq.get()) == 0: return
        if self.swingl != NONE and self.swingr != NONE:
            A = self.swingl[2]
            B = self.vq
            C = self.swingr[2]
            AB = B - A
            BC = C - B
            if DEBUG:
                print('\n\n\nAB: %f' % AB)
                print('BC: %f' % BC)
                print('A: %f' % A)
                print('B: %f' % B)
                print('C: %f' % C)
            self.sechd = abs((AB - BC) / (2 * (AB+BC)) * 100)
            #print('2: %f' % self.sechd)
            #self.sechd = (( B - ((C+A)/2) ) / (C - A) ) * 100
            #print('2: %f' % self.sechd)

    # calculate gain, power diss, output impedance, etc.
    def calculate_gain_impedance(self):
        valve = self.str_valve.get()
        mu = self.mu
        ra = self.ra
        if len(self.etr_Ra.get()) == 0: return
        Ra = float(self.etr_Ra.get())
        if len(self.etr_rl.get()) == 0: return
        if len(self.etr_rl.get()) != 0 and self.can_convert_to_float(self.etr_rl.get()) == False: return
        Rl = float(self.etr_rl.get())

        #sin cap
        if not self.has_ck():
            if len(self.etr_Rk.get()) == 0: return
            if len(self.etr_Rk.get()) != 0 and self.can_convert_to_float(self.etr_Rk.get()) == False: return
            Rk = float(self.etr_Rk.get())
            g=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra+(Rk*(mu+1)))
            gdb=(math.log10(g))*20
            aoi =(Ra*(ra+(Rk*(mu+1))))/(Ra+ra+(Rk*(mu+1)))
            # anode load is Ra in parallel with Rl
            coi = 0 if Rk == 0 else 1/((1/((1/((1/Ra)+(1/Rl))+ra)/(mu+1)))+(1/Rk))
            self.str_calculations.set('A: %.1f %.1f dB, P: %.2f W, anode output impedance: %d ohms, cathode output impedance: %d ohms' % (g, gdb, self.vq * self.iq / 1000, aoi, coi))
            Cga = self.specs.loc[self.specs['valve']  == valve ]['Cga'].iloc[0]
            CgAEA = self.specs.loc[self.specs['valve']  == valve ]['CgAEA'].iloc[0]
            Cf = 0
            if len(self.str_cf.get()) != 0 and self.can_convert_to_float(self.str_cf.get()) == TRUE:
                Cf = float(self.str_cf.get())
            miller_capacitance = (Cf+Cga)*(g+1)
            total_input_capacitance = CgAEA + miller_capacitance
            self.results += [
                ('A', '%.1f' % g, ''),
                ('A', '%.1f' % gdb, 'dB'),
                ('P', '%.2f' % (self.vq * self.iq / 1000), 'W'),
                ('Anode output impedance', '%d' % aoi, 'ohms'),
                ('Cathode output impedance', '%d' % coi, 'ohms'),
                ('Total input capacitance', '%.1f' % total_input_capacitance, 'pF'),
                ('Miller capacitance', '%.1f' % miller_capacitance, 'pF'),
            ]
            self.str_calculations.set(self.str_calculations.get() + ', Total_Input_Capacitance: %d pf (Miller: %d pf)' % (total_input_capacitance, miller_capacitance))
            self.calculate_cutoff(aoi, total_input_capacitance, mu, ra)
        else:
            gcc=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra)
            gdb=(math.log10(gcc))*20
            aoi = (Ra*ra)/(Ra+ra)
            self.str_calculations.set('A: %.1f %.1f dB, P: %.2f W, anode output impedance: %d ohms' % (gcc, gdb, self.vq * self.iq / 1000, aoi))
            Cga = self.specs.loc[self.specs['valve']  == valve ]['Cga'].iloc[0]
            CgAEA = self.specs.loc[self.specs['valve']  == valve ]['CgAEA'].iloc[0]
            Cf = 0
            if len(self.str_cf.get()) != 0 and self.can_convert_to_float(self.str_cf.get()) == TRUE:
                Cf = float(self.str_cf.get())
            miller_capacitance = (Cf+Cga)*(gcc+1)
            total_input_capacitance = CgAEA + miller_capacitance
            self.results += [
                ('A', '%.1f' % gcc, ''),
                ('A', '%.1f' % gdb, 'dB'),
                ('P', '%.2f' % (self.vq * self.iq / 1000), 'W'),
                ('Anode output impedance', '%d' % aoi, 'ohms'),
                ('Total input capacitance', '%.1f' % total_input_capacitance, 'pF'),
                ('Miller capacitance', '%.1f' % miller_capacitance, 'pF'),
            ]
            self.str_calculations.set(self.str_calculations.get() + ', Total_Input_Capacitance: %d pf (Miller: %d pf)' % (total_input_capacitance, miller_capacitance))
            self.calculate_cutoff(aoi, total_input_capacitance, mu, ra)


        """
        #sin cap
        g=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra+(Rk*(mu+1)))
        gdb=(LOG10(g))*20
        anode output impedance =(Ra*(ra+(Rk*(mu+1))))/(Ra+ra+(Rk*(mu+1)))
        cathode output impedance = 1/((1/((1/((1/Ra)+(1/Rl))+ra)/(mu+1)))+(1/Rk))
        total input capacitance = Cgaea +((Cf+Cga)*(g+1))
        #####################################
        #con cap
        gcc=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra)
        gdb=(LOG10(gcc))*20
        anode output impedance = (Ra*ra)/(Ra+ra)
        total input capacitance = Cgaea +((Cf+Cga)*(gcc+1))
        #####################################
        cutoff frequencies: see calculate_cutoff
        """

    # cutoff frequencies. Each one is calculated on its own, as if the others did not exist
    def calculate_cutoff(self, zo, cin, mu, ra):
        Ra = float(self.etr_Ra.get())
        Rl = float(self.etr_rl.get())
        Rk = float(self.etr_Rk.get())
        res = []

        # low frequencies: Co with anode output impedance + Rl (-3dB)
        if self.etr_co.get().strip() != '':
            Co = float(self.etr_co.get()) / 1e9
            f = 1/(2*math.pi*(zo+Rl)*Co)
            res.append('low (Co): %s -3 dB' % self.format_freq(f))
            self.results.append(('Low cutoff (Co), -3 dB', '%.1f' % f, 'Hz'))

        # high frequencies: Rg with total input capacitance (-3dB). Source impedance is not included
        if self.etr_rg.get().strip() != '' and float(self.etr_rg.get()) > 0:
            Rg = float(self.etr_rg.get())
            f = 1/(2*math.pi*Rg*cin/1e12)
            res.append('high (Rg): %s -3 dB' % self.format_freq(f))
            self.results.append(('High cutoff (Rg), -3 dB', '%.0f' % f, 'Hz'))

        # Ck: frequency where gain, in dB, is halfway between the bypassed and unbypassed values
        if self.has_ck() and Rk > 0:
            Ck = float(self.etr_ck.get()) / 1e6
            step = 1 + Rk*(mu+1)/(1/((1/Ra)+(1/Rl)) + ra)
            f = math.sqrt(step)/(2*math.pi*Rk*Ck)
            drop = 10*math.log10(step)
            res.append('Ck half boost: %s -%.1f dB' % (self.format_freq(f), drop))
            self.results.append(('Ck half boost, -%.1f dB' % drop, '%.1f' % f, 'Hz'))

        text = 'Q: mu: %.1f, ra: %d ohms%s' % (mu, ra, self.mu_ra_note)
        if res: text += ' | Cutoff: ' + ', '.join(res)
        self.str_cutoff.set(text)

    def format_freq(self, f):
        if f >= 1000: return '%.1f kHz' % (f/1000)
        if f >= 100: return '%.0f Hz' % f
        return '%.1f Hz' % f

window = Tk()
window.title('andmarti Load Line Plotter')
#window.state('zoomed')
start = mclass(window)
window.mainloop()

# CHANGELOG
# ---------
# 2026-12-17 - bug fixes (calculation formulas were not changed)
#  - Rl is mandatory.
#  - Parameters are validated. If one is invalid, the plot and the previous
#    results are cleared and the reason is shown in red.
#  - Input swing: points without data (NaN) are no longer taken as crossings
#    with the load line. A message is shown if the swing is out of the range
#    of the valve curves, or if the grid goes positive.
#  - 2HD is only shown if both ends of the current swing exist. It used to
#    keep the previous swing when the swing was disabled.
#  - Ck = 0.0 is now the same as 0 or empty (no bypass capacitor).
#  - Xmax and Ymax accept decimals, and Y axis ticks adapt to Ymax.
#  - Rk = 0 is accepted: the operating point is on the 0V grid curve.
#  - A message is shown if there is no operating point, instead of crashing.
#  - Grid curves use monotone interpolation (PCHIP), so they never go below
#    0 mA, and they are drawn up to the edge of the plot or their last point.
#
# 2026-12-17 - new features
#  - Cutoff frequencies: Co with Rl, Rg with input capacitance, and Ck.
#  - The Miller part of the total input capacitance is shown.
#  - Rg and Co are validated. Leave them empty to skip their cutoff frequency.
#
# 2026-12-17 - calculations
#  - One valve model, interpolated from valves_data.csv, is used for everything.
#    It replaces the parabolic fit (operating point) and griddata (swing), whose
#    differences showed up as false 2HD.
#  - DC load line: Ra + Rk (it was only Ra).
#  - mu and ra are calculated at the operating point. valves_specs.csv values
#    are only used if the curves are not enough.
#  - AC load line with Ra in parallel with Rl. The swing is calculated on it, and
#    includes cathode feedback if there is no Ck.
#  - 2HD is an estimate: it is very sensitive to reading errors in the curves.
#  - Miller capacitance uses A + 1.
#  - Anode to ground voltage, mu and ra are shown.
#
# 2026-12-17 - others
#  - QUIT closes the window instead of creating a second one.
#  - README: added pandas, numpy and pillow to the requirements.
#  - Cursor position moved next to the checkboxes: it was hidden by the Windows taskbar.
#  - Vq is labeled as Vak, and anode to ground voltage has its own row.
#
# 2026-12-17 - full review
#  - Grid curves are extended above their last point (Va linear with Ia^(2/3)) to
#    interpolate their neighbours. Va used to jump up to 1.7 V where a curve ended,
#    which affected mu, ra and 2HD near that point.
#  - Cathode output impedance: the anode load is Ra in parallel with Rl (it was only Ra).
#  - valves_data.csv: spaces around names do not matter, curves can start above 0 mA or
#    with several 0 mA points, and Pmax is optional.
#  - A message is shown if the data of a valve is missing or wrong, instead of crashing.
#  - README: full usage guide.
#
# 2026-12-17 - export
#  - EXPORT saves the plot (.png) and the parameters and results (.csv).
#
# 2026-12-20
#  - Wider valve list, for longer names.
#  - Plate voltage and current are shown next to the mouse when it is over the plot,
#    with dashed lines to both axes.
#  - The valve list shows up to 20 valves before the scrollbar.
#  - The output swing is shown: anode to ground (min, max and Vpp). Without Ck also the Vak and
#    cathode swings, because the cathode follows the signal. It is also exported.
#  - Each result has its own color in the two result lines. Errors are still shown in red.
#  - Help (? button): the whole README inside the program. The how it is calculated part of the
#    README now explains the interpolation, Q, swing and mu/ra in detail.
#  - Removed the old TODO list: the cutoff frequencies cover the frequency response, and the
#    plot is fast enough when it is redrawn.
#  - Fixed: the legend could be repeated (e.g. after opening the help), because a refresh could
#    start inside another one while the plot was being drawn.
#
# 2026-12-21
#  - A curve can be split in several lines of valves_data.csv with the same valve and grid voltage
#    (for example, measured and extrapolated points from curve_tracer.py): its points are sorted by
#    voltage before checking them.
#
# 2026-12-24
#  - With input signal swing checked, dotted lines go from both ends of the swing to the X axis, with
#    their anode voltage (Vak) written next to the axis.
#  - The swing line also shows the Vak swing (min, max and Vpp), the same values as on the X axis.
#    It is exported too.
#  - The output swing is now shown next to the input signal swing checkbox, so the result lines are
#    shorter. Before, the window could be wider than the screen and be cut on the left. If a result
#    line is still wider than the screen, it goes on in a second line.
