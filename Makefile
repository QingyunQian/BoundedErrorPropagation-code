.PHONY: help verify trace test check

PYTHON ?= python3

help:
	@echo "verify  Run finite bit-mask consistency checks (checks/finite_checks.py)"
	@echo "trace   Recompute and audit the r=1 minimum-weight trace (checks/weight_trace.py --audit)"
	@echo "test    Run automated reproducibility unit tests"
	@echo "check   Compile-check Python files and run the full reproducibility suite"

verify:
	$(PYTHON) -B checks/finite_checks.py

trace:
	$(PYTHON) -B checks/weight_trace.py --audit

test:
	$(PYTHON) -B -m unittest discover -s tests -v

check:
	$(PYTHON) -B -m compileall -q checks tests
	$(MAKE) test PYTHON=$(PYTHON)
