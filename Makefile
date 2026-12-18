.PHONY: test ledger figures clean

test:
	python3 -m pytest -q

ledger:
	python3 -m analysis.check_ledger

figures:
	python3 -m analysis.make_figures

clean:
	find . -name __pycache__ -prune -exec rm -rf {} +
	rm -rf .pytest_cache
