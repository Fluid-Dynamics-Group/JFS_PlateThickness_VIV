#  ___________________________________   _______________________________________________________
# /-----------------------------------\ /-------------------------------------------------------\
# |   (         (                (     |  This source code is part of FELiCS                     |
# |   )\ )     ) )        (      )\ )  |  (F)inite (E)lement (Li)nearized (C)ombustion (S)olver  |
# |  (()/(  (  (()/( (    )\   (()/(   |                                                         |
# |  /(_)) )\  /(_)))\  (((_)  /(_))   |  Licensed under the GNU GPLv3                           |
# |  (_)_)((_) (_)) ((_) )\___ (_))    |                                                         |
# |  | __|| __|| |   (_)((/ __|/ __|   |  (C) 2018-2025: The FELiCS Developers (www.felics.eu)   |
# |  | _| | _| | |__ | | | (__ \__ \   |  Visit          www.felics.eu                           |
# |  |_|  |___||____||_|  \___||___/   |  Contact        info@felics.eu                          |
# \___________________________________/ \_______________________________________________________/
#
"""Annotated scatter plot of the direct global spectrum.

Reads the eigenvalues from 'spectrum.csv', separates the damped branch from the
unstable eigenvalues and marks the leading global mode. The shift that was used
for the shift-invert search ('EigenValueGuess' in the settings file) is drawn as
well, so that it can be told apart from the eigenvalue it converged to.
"""

# Standard libraries
import csv
import json
import os

# Third party libraries
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SPECTRUM_FILE_PATH = './output_dir/spectrum.csv'
SETTINGS_FILE_PATH = './modal.json'
FIGURE_FILE_PATH = 'eigenvalues_scatter_plot_annotated.png'

SURFACE_COLOR = '#fcfcfb'
TEXT_PRIMARY_COLOR = '#0b0b0b'
TEXT_SECONDARY_COLOR = '#52514e'
TEXT_MUTED_COLOR = '#87867f'
DAMPED_COLOR = '#2a78d6'
UNSTABLE_COLOR = '#eb6834'


def read_spectrum(filePath):
    """Read the eigenvalues of a FELiCS spectrum file.

    Parameters
    ----------
    filePath : str
        Path to the CSV file written by ``ModeCollection.export_spectrum_to_csv``.

    Returns
    -------
    list of complex
        The eigenvalues omega contained in the file.
    """
    eigenvalues = []
    with open(filePath, 'r', newline='') as spectrumFile:
        reader = csv.reader(spectrumFile)
        next(reader)
        for row in reader:
            if len(row) >= 2:
                eigenvalues.append(complex(float(row[0]), float(row[1])))
    return eigenvalues


with open(SETTINGS_FILE_PATH) as settingsFile:
    settings = json.load(settingsFile)
guesses = [complex(str(value)) for value in settings['Numerics']['EigenValueGuess']]
caseName = os.path.basename(
    os.path.dirname(os.path.dirname(os.path.abspath(SETTINGS_FILE_PATH)))
)

eigenvalues = read_spectrum(SPECTRUM_FILE_PATH)
if not eigenvalues:
    raise SystemExit('No eigenvalues in %s' % SPECTRUM_FILE_PATH)

# The leading mode is the least damped eigenvalue whatever its sign: a splitter
# plate can stabilise the wake completely, in which case none of them grow.
ordered = sorted(eigenvalues, key=lambda omega: -omega.imag)
leadingMode = ordered[0]
unstable = [omega for omega in ordered if omega.imag > 0.0 and omega != leadingMode]
damped = [omega for omega in ordered[1:] if omega.imag <= 0.0]

figure, axes = plt.subplots(figsize=(10.0, 6.8))
figure.patch.set_facecolor(SURFACE_COLOR)
axes.set_facecolor(SURFACE_COLOR)

axes.grid(
    True,
    color='#e3e2dd',
    linewidth=0.8,
    zorder=0,
)
axes.set_axisbelow(True)
for spineName in ('top', 'right'):
    axes.spines[spineName].set_visible(False)
for spineName in ('left', 'bottom'):
    axes.spines[spineName].set_color('#d5d4cf')

# Neutral stability line: eigenvalues above it grow, below it decay.
axes.axhline(
    0.0,
    color=TEXT_SECONDARY_COLOR,
    linewidth=1.4,
    linestyle=(0, (6, 4)),
    zorder=1,
)
axes.text(
    0.012,
    0.0,
    'neutral stability',
    transform=axes.get_yaxis_transform(),
    color=TEXT_SECONDARY_COLOR,
    fontsize=11,
    va='bottom',
    ha='left',
    zorder=1,
)

axes.scatter(
    [omega.real for omega in damped],
    [omega.imag for omega in damped],
    s=42,
    facecolor=DAMPED_COLOR,
    edgecolor=SURFACE_COLOR,
    linewidth=1.0,
    label='damped branch (%d)' % len(damped),
    zorder=2,
)
axes.scatter(
    [omega.real for omega in unstable],
    [omega.imag for omega in unstable],
    s=72,
    facecolor=UNSTABLE_COLOR,
    edgecolor=SURFACE_COLOR,
    linewidth=1.2,
    label='unstable, subdominant (%d)' % len(unstable),
    zorder=3,
)
axes.scatter(
    [leadingMode.real],
    [leadingMode.imag],
    s=230,
    facecolor=UNSTABLE_COLOR,
    edgecolor=SURFACE_COLOR,
    linewidth=2.4,
    label='leading mode (%s)'
    % ('unstable' if leadingMode.imag > 0.0 else 'stable'),
    zorder=5,
)
axes.scatter(
    [leadingMode.real],
    [leadingMode.imag],
    s=560,
    facecolor='none',
    edgecolor=UNSTABLE_COLOR,
    linewidth=1.4,
    alpha=0.55,
    zorder=4,
)

# The shift is an input of the solver, not a result; showing it makes clear that
# the leading eigenvalue is not simply an echo of the target.
axes.scatter(
    [guess.real for guess in guesses],
    [guess.imag for guess in guesses],
    s=110,
    marker='x',
    color=TEXT_MUTED_COLOR,
    linewidth=1.8,
    label='shift (EigenValueGuess)',
    zorder=5,
)

frequencies = [omega.real for omega in eigenvalues]
growths = [omega.imag for omega in eigenvalues] + [guess.imag for guess in guesses]

# The legend occupies the upper right, so a callout drawn to the right of a
# high eigenvalue is hidden underneath it. Send the label left whenever the
# leading mode is high enough to reach that band, and otherwise place it on
# whichever side of the spectrum has room.
reachesLegendBand = leadingMode.imag > min(growths) + 0.6 * (max(growths) - min(growths))
labelOnLeft = (
    reachesLegendBand
    or leadingMode.real > 0.5 * (min(frequencies) + max(frequencies))
)

axes.annotate(
    ('leading mode (%s)\n' % ('unstable' if leadingMode.imag > 0.0 else 'stable'))
    + r'$\omega = %.4f %+.4f\,\mathrm{i}$' % (leadingMode.real, leadingMode.imag)
    + '\n'
    + r'growth $%.3f$,  St $= %.4f$' % (leadingMode.imag, leadingMode.real / (2.0 * 3.141592653589793)),
    xy=(leadingMode.real, leadingMode.imag),
    xytext=(-16, -18) if labelOnLeft else (16, -18),
    textcoords='offset points',
    color=TEXT_PRIMARY_COLOR,
    fontsize=12,
    ha='right' if labelOnLeft else 'left',
    va='top',
    linespacing=1.5,
    arrowprops=dict(
        arrowstyle='-',
        color=TEXT_SECONDARY_COLOR,
        linewidth=1.0,
        shrinkA=4,
        shrinkB=14,
    ),
    zorder=6,
)

for omega in unstable:
    axes.annotate(
        r'$%.3f %+.3f\,\mathrm{i}$' % (omega.real, omega.imag),
        xy=(omega.real, omega.imag),
        xytext=(6, 7),
        textcoords='offset points',
        color=TEXT_SECONDARY_COLOR,
        fontsize=10,
        zorder=6,
    )

axes.margins(x=0.08)

axes.set_title(
    '%s  -  direct global spectrum at Re = 150' % caseName,
    color=TEXT_PRIMARY_COLOR,
    fontsize=16,
    pad=16,
    loc='left',
)
axes.set_xlabel(
    r'$\omega_r$  (frequency)',
    color=TEXT_PRIMARY_COLOR,
    fontsize=13,
    labelpad=10,
)
axes.set_ylabel(
    r'$\omega_i$  (growth rate)',
    color=TEXT_PRIMARY_COLOR,
    fontsize=13,
    labelpad=10,
)
axes.tick_params(
    colors=TEXT_SECONDARY_COLOR,
    labelsize=11,
    length=0,
)

legend = axes.legend(
    loc='upper right',
    frameon=True,
    fontsize=11,
    labelcolor=TEXT_SECONDARY_COLOR,
    borderpad=0.8,
    handletextpad=0.6,
)
legend.get_frame().set_facecolor(SURFACE_COLOR)
legend.get_frame().set_edgecolor('#d5d4cf')
legend.get_frame().set_linewidth(0.8)

figure.subplots_adjust(left=0.10, right=0.975, top=0.90, bottom=0.11)
figure.savefig(
    FIGURE_FILE_PATH,
    dpi=160,
    facecolor=SURFACE_COLOR,
)
plt.close(figure)

print('Wrote %s' % FIGURE_FILE_PATH)
print('Leading global mode: %.9f %+.9fj' % (leadingMode.real, leadingMode.imag))
