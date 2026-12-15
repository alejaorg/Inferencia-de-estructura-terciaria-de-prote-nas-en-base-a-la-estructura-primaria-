import random
from contextlib import contextmanager

import numpy as np


@contextmanager
def seeded_random(seed):
    if seed is None:
        yield
        return

    python_state = random.getstate()
    numpy_state = np.random.get_state()

    random.seed(seed)
    np.random.seed(seed)

    try:
        yield
    finally:
        random.setstate(python_state)
        np.random.set_state(numpy_state)
