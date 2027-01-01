# huboak (Python)

Implementação em Python das transformações **OAK-Q**, **OAK-Q\*** e **OAK-S**, com baselines (**Box-Cox**, **Yeo-Johnson**, **ORQ**, **SHASH**) e suíte de auditoria fora da amostra sem `set.seed` fixo (registrando `SeedSequence.entropy`).

## Uso rápido

```bash
pip install -e .
python benchmarks/run_benchmark.py --reps 25 --m-test 200 --include-synthetic
pytest -q
```

