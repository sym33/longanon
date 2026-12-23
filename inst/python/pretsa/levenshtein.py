"""Independent edit distance for PRETSA's @-separated activity sequences.

Written for longanon; no Wikibooks implementation is redistributed.
"""
def levenshtein(first, second):
    a = first.split("@")
    b = second.split("@")
    previous = list(range(len(b) + 1))
    for row, token in enumerate(a, 1):
        current = [row]
        for column, other in enumerate(b, 1):
            current.append(min(current[-1] + 1,
                               previous[column] + 1,
                               previous[column - 1] + (token != other)))
        previous = current
    return previous[-1]
