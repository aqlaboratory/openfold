"""Exercise the exact trainer filtering assignments without importing GPU dependencies."""
import ast
import unittest
from pathlib import Path
from types import SimpleNamespace

SOURCE = Path(__file__).resolve().parents[1] / "train_openfold.py"

def forwarded(**kwargs):
    tree = ast.parse(SOURCE.read_text())
    main = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main")
    assignments = [n for n in main.body if isinstance(n, ast.Assign) and
                   any(isinstance(t, ast.Name) and t.id in {"trainer_kws", "trainer_args"}
                       for t in n.targets)]
    assert len(assignments) == 2, "Trainer filtering moved; review extraction"
    namespace = {"args": SimpleNamespace(**kwargs)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(SOURCE), "exec"), namespace)
    return namespace["trainer_args"]

class TrainerArgumentForwarding(unittest.TestCase):
    def test_explicit_accumulation_reaches_trainer(self):
        self.assertEqual(forwarded(accumulate_grad_batches=8, max_epochs=2, unrelated="x"),
                         {"accumulate_grad_batches": 8, "max_epochs": 2})

    def test_default_accumulation_reaches_trainer(self):
        self.assertEqual(forwarded(accumulate_grad_batches=1), {"accumulate_grad_batches": 1})

    def test_existing_options_and_exclusions(self):
        self.assertEqual(forwarded(precision="bf16", num_nodes=2, seed=7),
                         {"precision": "bf16", "num_nodes": 2})

if __name__ == "__main__":
    unittest.main()
