"""Splitting comma-separated cell type lists."""

from typing import List

_OPEN, _CLOSE = "([{", ")]}"


def split_labels(text: str, separators: str = ",") -> List[str]:
    """Split a list of cell types, leaving separators inside brackets alone.

    "Enteric glia (mature, PLP1+), Schwann cell" gives two labels, not three.
    Text with unbalanced brackets is split at every separator.
    """
    text = str(text)
    parts, current, depth = [], "", 0
    for char in text:
        if char in _OPEN:
            depth += 1
        elif char in _CLOSE:
            depth -= 1
            if depth < 0:
                break
        if depth == 0 and char in separators:
            parts.append(current)
            current = ""
        else:
            current += char
    if depth != 0:
        for separator in separators[1:]:
            text = text.replace(separator, separators[0])
        return [part.strip() for part in text.split(separators[0])]
    return [part.strip() for part in parts + [current]]
