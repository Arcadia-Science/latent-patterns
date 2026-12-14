"""Guard against accepting incomplete or silently changed long-run outputs."""
import tempfile
import time
import unittest
from pathlib import Path
from pipeline.run import Run, atomic_npz
import numpy as np

class CheckpointTests(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
  self.run=Run.__new__(Run);self.run.out=Path(self.tmp.name)
  self.run.log=self.run.out/'stages.json';self.run.stages={}
 def test_complete_checkpoint_reused(self):
  p=self.run.out/'values.npz';atomic_npz(p,values=np.arange(4))
  self.run.record('example',[p],time.perf_counter())
  self.assertTrue(self.run.done('example'))
  np.testing.assert_array_equal(np.load(p)['values'],np.arange(4))
 def test_modified_checkpoint_rejected(self):
  p=self.run.out/'values.npz';atomic_npz(p,values=np.arange(4))
  self.run.record('example',[p],time.perf_counter())
  atomic_npz(p,values=np.arange(5))
  with self.assertRaisesRegex(RuntimeError,'integrity failure'):self.run.done('example')
 def test_missing_checkpoint_rejected(self):
  p=self.run.out/'values.npz';atomic_npz(p,values=np.arange(4))
  self.run.record('example',[p],time.perf_counter());p.unlink()
  with self.assertRaisesRegex(RuntimeError,'integrity failure'):self.run.done('example')
 def test_unfinished_stage_not_skipped(self):
  self.assertFalse(self.run.done('not_recorded'))

if __name__=='__main__':unittest.main()
