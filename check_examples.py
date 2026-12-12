"""Reproduce the indoor counter swab at its archived penalty."""
from pathlib import Path

import numpy as np

from estimate import estimate


with np.load(Path(__file__).with_name('indoor_example.npz')) as sample:
    penalty = int(sample['penalty'])
    fit = estimate(sample['refs'], sample['labels'], sample['ids'], sample['target'], penalty=penalty)
    assert fit['penalty'] == penalty and fit['labels'] == sample['output_labels'].tolist()
    for expected, fitted in [('expected', 'corrected'), ('expected_initial', 'initial'),
                             ('expected_response', 'omission_response')]:
        np.testing.assert_allclose(fit[fitted], sample[expected], atol=2e-5, rtol=0)
    print(f"Counter 3 (penalty {penalty})")
    for name, fraction in zip(fit['labels'], fit['corrected']):
        print(f"{name}\t{100 * fraction:.3f}%")
