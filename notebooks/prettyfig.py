import os
import locale
from pathlib import Path

_SHARED_PREAMBLE: str = ""

os.environ["LANG"] = "C.UTF-8"
os.environ["LC_ALL"] = "C.UTF-8"
locale.setlocale(locale.LC_ALL, "C.UTF-8")

texlive2026 = "/nfs/scistore26/saricgrp/fwodacze/texlive/2026/bin/x86_64-linux"
os.environ["PATH"] = texlive2026 + ":" + os.environ["PATH"]
os.environ["TEXMFVAR"] = "/nfs/scistore26/saricgrp/fwodacze/texlive/2026/texmf-var"
os.environ["TEXMFCONFIG"] = "/nfs/scistore26/saricgrp/fwodacze/texlive/2026/texmf-config"

import matplotlib as mpl

def load_pretty_figure_setup():
    # if mpl seems to work with the wrong latex executable, uncomment and adapt path according to your installation
    # os.environ["PATH"] = os.path.expanduser("~/texlive/2026/bin/x86_64-linux") + ":" + os.environ["PATH"]
    
    SHARED_PREAMBLE = R"""
        \usepackage{graphicx}
        \DeclareMathOperator{\arcsreg}{arcsreg}
        \DeclareMathOperator{\km}{k_\mathrm{m}}
        \DeclareMathOperator{\fbi}{f_\mathrm{bi}}
        \DeclareMathOperator{\eps}{\epsilon_{\mathrm{mc}}}
        \DeclareMathOperator{\epscrit}{\epsilon_{\mathrm{mc}}^*}
        \DeclareMathOperator{\uf}{u_{\mathrm{f}}}
        \DeclareMathOperator{\kBT}{k_\mathrm{B}T}
        """[
        1:
    ]

    rc_params_setup()
    print("Pretty figure set-up loaded.")

def rc_params_setup():
    mpl.use("pgf")
    mpl.rcParams["font.family"] = "serif"
    mpl.rcParams["text.usetex"] = True
    mpl.rcParams["figure.constrained_layout.use"] = True
    mpl.rcParams.update(mpl_rcParams_avenir())
    mpl.rcParams["pgf.texsystem"] = "lualatex"
    # mpl.rcParams["text.latex.preamble"] = mpl.rcParams['pgf.preamble'] #R"\usepackage{amsmath}\usepackage{lmodern}"
    mpl.rcParams["text.latex.preamble"] = (
        R"""
    \usepackage{lmodern}
    \usepackage{amsmath}
    \usepackage{unicode-math}
    """
        + "\n"
        + _SHARED_PREAMBLE
    )

def mpl_rcParams_avenir():
    rcParams = {}
    rcParams["font.family"] = "sans-serif"
    rcParams["font.cursive"] = ["Optima"]
    rcParams["text.usetex"] = True
    # rcParams['text.latex.unicode']= True
    rcParams["pgf.texsystem"] = "lualatex"
    rcParams["pgf.rcfonts"] = False
    rcParams["pgf.preamble"] = (
        R"""
    \usepackage[utf8x]{inputenc}
    \usepackage[T1]{fontenc}
    \usepackage{fontspec}
    \usepackage{amsmath}
    \usepackage{unicode-math}
    \setmainfont[
        Scale=.9,
        ItalicFont={Open Sans Italic},
        BoldFont={Open Sans Bold},
        BoldItalicFont={Open Sans Bold Italic}
    ]{Open Sans}
    \setmathfont{Latin Modern Math}
    \setmathfont[
        range=\mathup/{latin,Latin,num},
        Scale=.9
    ]{Open Sans}
    \setmathfont[
        range=\mathit/{latin,Latin},
        Scale=.9
    ]{Open Sans}
    \setsansfont[
        Scale=.9,
        ItalicFont={Open Sans Italic},
        BoldFont={Open Sans Bold},
        BoldItalicFont={Open Sans Bold Italic}
    ]{Open Sans}
    \renewcommand{\setmainfont}{}
    \renewcommand{\sffamily}{}
    """[ # Open Sans here used to be Avenir, but this is not a system font for linux
            1:
        ]
        + "\n"
        + _SHARED_PREAMBLE
    )
    return rcParams

def main():
    load_pretty_figure_setup()
    
if __name__ == "__main__":
    main()