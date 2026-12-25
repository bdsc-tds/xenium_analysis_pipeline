"""`basis segment`, with one setting the command line does not offer: the cell types are redrawn every CT_INTERVAL iterations
(environment variable). 1, every iteration, is a normal run.   CT_INTERVAL=20 python3 basis_segment.py segment ..."""

import functools
import os

import basis.tl

basis.tl.segment = functools.partial(basis.tl.segment, cell_label_sample_interval=int(os.environ["CT_INTERVAL"]))

from basis.cli import app  # noqa: E402

app(prog_name="basis")
