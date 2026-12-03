"""Synthetic-image error bench for the visualisation test (docs/SYNTHETIC_BENCH_SPEC.md).

[A] truth -> [B] render -> [C] sensor -> [D] pipeline -> [E] evaluate. The pipeline in
``bench.pipeline`` is the one meant for the real recordings; the bench only feeds it images
whose answer is known, so every error it reports is measured, not predicted.

Run from the repository root with the model on the path::

    PYTHONPATH=src python -m bench.run            # all cases in bench/configs/
    PYTHONPATH=src python -m bench.run baseline   # one config
"""
