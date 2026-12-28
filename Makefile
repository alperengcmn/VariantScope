.PHONY: install lint format types test check example data build clean

install:
	python -m pip install -e ".[dev]"

lint:
	ruff check .
	ruff format --check .

format:
	ruff check --fix .
	ruff format .

types:
	mypy

test:
	pytest --cov --cov-report=term-missing --cov-fail-under=90

check: lint types test

data:
	python scripts/generate_example_data.py

example:
	bash scripts/run_example.sh

build:
	python -m build
	python -m twine check dist/*

clean:
	rm -rf build dist htmlcov .coverage .mypy_cache .pytest_cache .ruff_cache
