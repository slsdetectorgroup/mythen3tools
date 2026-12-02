import numpy as np


def setbit(bit, word):
    mask = 1 << bit
    if isinstance(word, np.generic):
        mask = word.dtype.type(mask)
    return word | mask


def setbit_arr(bit, arr):
    arr |= arr.dtype.type(1 << bit)


def clearbit(bit, word):
    if isinstance(word, np.generic):
        # invert in the type of the word: ~(1 << bit) is negative and does
        # not convert to an unsigned type
        return word & ~word.dtype.type(1 << bit)
    return word & ~(1 << bit)


def clearbit_arr(bit, arr):
    arr &= ~arr.dtype.type(1 << bit)
