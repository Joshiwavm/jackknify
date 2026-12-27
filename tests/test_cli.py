"""Exercise the command line without importing CASA or using telescope data."""

import contextlib
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from jackknify_cli import main


class TestCLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.source = Path(tmp.name).resolve() / "input set.ms"
        self.source.mkdir()
        (self.source / "table.dat").touch()
        self.output = self.source.parent / "noise"
        self.args = [
            "--msname", str(self.source) + os.sep, "--outdir", str(self.output),
            "--field", "3", "--band", "Band7", "--array", "C7", "--spws", "0", "1",
        ]
        self.jack = Mock()
        package = SimpleNamespace(Jack=self.jack, RESOLUTIONS={("C7", "Band7"): 0.06})
        self.metadata = Mock()
        self.metadata.nfields.return_value = 4
        self.metadata.spwsforfield.return_value = [0, 1]
        self.metadata.datadescids.side_effect = lambda spw: [1 - spw]
        self.metadata.corrtypesforpol.return_value = [9, 12]
        self.table = Mock()
        self.table.colnames.return_value = ["DATA", "CORRECTED_DATA"]
        tools = SimpleNamespace(msmetadata=lambda: self.metadata, table=lambda: self.table)
        modules = patch.dict(sys.modules, {"jackknify": package, "casatools": tools})
        modules.start()
        self.addCleanup(modules.stop)

    def test_run(self):
        cwd = Path.cwd()
        self.jack.return_value.run.side_effect = lambda **kw: self.assertEqual(
            Path.cwd(), self.output
        )
        main(self.args + ["--data-col", "CORRECTED_DATA", "--iters", "3", "--seed", "7"])
        self.jack.assert_called_once_with(
            fname=str(self.source), outdir="./", fields=["3"], spws=[["0", "1"]],
            band="Band7", array="C7", data_col="corrected_data", data_desc_ids=[[1, 0]],
        )
        self.jack.return_value.run.assert_called_once_with(samples=3, seed=7)
        self.assertEqual(Path.cwd(), cwd)

    def test_restore_cwd_on_error(self):
        cwd = Path.cwd()
        self.jack.return_value.run.side_effect = RuntimeError("CASA failed")
        with self.assertRaises(RuntimeError):
            main(self.args)
        self.assertEqual(self.jack.call_args.kwargs["data_col"], "data")
        self.jack.return_value.run.assert_called_once_with(samples=1, seed=42)
        self.assertEqual(Path.cwd(), cwd)

    def test_invalid_selections(self):
        self.metadata.datadescids.side_effect = lambda spw: [0, 1]
        for i, options in enumerate((["--field", "5"], ["--spws", "2"], ["--spws", "0"])):
            with self.subTest(options=options), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    output = self.output.with_name(f"bad-{i}")
                    main(self.args + ["--outdir", str(output)] + options)
                self.assertEqual(error.exception.code, 2)
                self.jack.assert_not_called()
        self.assertEqual(self.metadata.close.call_count, 3)

    def test_missing_column(self):
        self.table.colnames.return_value = ["DATA"]
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            main(self.args + ["--data-col", "CORRECTED_DATA"])
        self.table.close.assert_called_once()
        self.jack.assert_not_called()

    def test_cross_hands_rejected(self):
        self.metadata.corrtypesforpol.return_value = [10, 11]
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            main(self.args)
        self.metadata.close.assert_called_once()
        self.jack.assert_not_called()

    def test_reject_output_inside_input_alias(self):
        alias = self.source.parent / "alias"
        alias.symlink_to(self.source, target_is_directory=True)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            main(self.args + ["--outdir", str(alias / "nested" / "output")])
        self.assertFalse((self.source / "nested").exists())

    def test_invalid_arguments(self):
        for options in (
            ["--msname", str(self.source.parent)],
            ["--outdir", str(self.source / "output")],
            ["--outdir", str(self.source.parent)],
            ["--iters", "0"],
            ["--seed", str(2**32 - 1), "--iters", "2"],
            ["--spws", "0", "0"],
            ["--field", "-2"],
            ["--data-col", "invalid"],
            ["--band", "Band2"],
        ):
            with self.subTest(options=options), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    main(self.args + options)
                self.assertEqual(error.exception.code, 2)
                self.jack.assert_not_called()
        self.assertFalse((self.source / "output").exists())
