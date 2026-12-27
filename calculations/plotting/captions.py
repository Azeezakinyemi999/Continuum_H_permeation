"""Numbers and words for figure captions and labels.

Every caption is a LaTeX figure environment written by code, headed "Do not edit the numbers by
hand" (``caption_tex``); every number in it is formatted here from a result, never typed.
"""
import re

import numpy as np


def tex_num(v, sig=2):
    """A number for a LaTeX caption: 0.66, 18, 490, or $10^{-7}$ and $2.5\\times10^{4}$ outside 0.01-1000;
    true minus signs."""
    v = float(v)
    if not np.isfinite(v):
        return "n/a"
    if v == 0:
        return "0"
    if 0.01 <= abs(v) < 1000:
        return f"{float(f'{v:.{sig}g}'):g}".replace("-", "$-$")
    k = int(np.floor(np.log10(abs(v))))
    a = float(f"{v / 10 ** k:.{sig}g}")
    if abs(a) >= 10:                                   # 9.996e-14 rounds to 10: write 1e-13
        a, k = a / 10, k + 1
    body = f"10^{{{k}}}" if abs(a) == 1 else f"{abs(a):g}\\times10^{{{k}}}"
    return f"${'-' if a < 0 else ''}{body}$"


def value_range(values, fmt="{:.2f}"):
    """'1.00', '0.51–0.52', or '−0.99 to −0.62' (true minus signs; 'to' when a value is negative)."""
    vals = sorted({float(fmt.format(v + 0.0)) for v in values})
    vals = [0.0 if v == 0 else v for v in vals]                    # no '−0.00'
    text = [fmt.format(v).replace("-", "\u2212") for v in vals]
    if len(text) == 1:
        return text[0]
    return f"{text[0]} to {text[-1]}" if vals[0] < 0 else f"{text[0]}–{text[-1]}"


def tex_join(items):
    """'a', 'a and b', 'a, b and c'."""
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def sci(v, sig=3):
    """A number for a key in mathtext: '0.426', '$5.98\\times10^{-7}$', with a true minus sign."""
    v = float(v)
    if v == 0 or not np.isfinite(v):
        return f"{v:g}"
    if 0.01 <= abs(v) < 1000:
        return f"{float(f'{v:.{sig}g}'):g}".replace("-", "−")
    k = int(np.floor(np.log10(abs(v))))
    a = float(f"{v / 10 ** k:.{sig}g}")
    if abs(a) >= 10:                                   # 9.996e-14 rounds to 10: write 1e-13
        a, k = a / 10, k + 1
    sign = "−" if a < 0 else ""
    return f"{sign}$10^{{{k}}}$" if abs(a) == 1 else f"{sign}${abs(a):g}\\times10^{{{k}}}$"


def bold_sci(v, sig=3):
    """``sci`` for a bold label on a figure: the mathtext part is bold too ('$\\mathbf{5.98\\times10^{-7}}$')."""
    return re.sub(r"\$(.+?)\$", lambda m: "$\\mathbf{" + m.group(1) + "}$", sci(v, sig))


def kj(v, digits=None, unit=True):
    """'52 kJ mol$^{-1}$' for keys, from kJ/mol, with a true minus sign; one decimal below 10."""
    if v is None or not np.isfinite(v):
        return "n/a"
    digits = (1 if abs(v) < 10 else 0) if digits is None else digits
    return f"{v:.{digits}f}".replace("-", "−") + (r" kJ mol$^{-1}$" if unit else "")


def tex_kj(v, digits=0):
    return "n/a" if v is None or not np.isfinite(v) else f"{v:.{digits}f}".replace("-", "$-$") + r"~kJ~mol$^{-1}$"


def caption_tex(name, module, text):
    return rf"""% Written by {module}. Do not edit the numbers by hand.
\begin{{figure}}
  \centering
  \includegraphics[width=180mm]{{{name}.pdf}}
  \caption{{{text}}}
  \label{{fig:{name}}}
\end{{figure}}
"""


_FORMULA = re.compile(r"(?<=[A-Z])(\d+)|(?<=[A-Z][a-z])(\d+)")


def sub(s):
    """'H2O and Cr2O3' -> 'H$_{2}$O and Cr$_{2}$O$_{3}$' for matplotlib text; text with $ is left alone."""
    s = str(s)
    return s if "$" in s else _FORMULA.sub(lambda m: f"$_{{{m.group(0)}}}$", s)
