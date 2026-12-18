PYTHON := .venv/bin/python
PYTEST := .venv/bin/pytest

.DEFAULT_GOAL := status
STEP_TESTS := test-A test-B test-C test-D test-E test-F test-G

.PHONY: test-0 $(STEP_TESTS) scan figures status

test-0:
	$(PYTEST) --collect-only -q tests
	$(PYTEST) -q tests/test_A.py::test_rest_threshold tests/test_A.py::test_slow_roll_attractor tests/test_B.py tests/test_D.py::test_drag_agreement

$(STEP_TESTS): test-%:
	$(PYTEST) -q tests/test_$*.py

test-A: figures

scan:
	OPENBLAS_NUM_THREADS=1 $(PYTHON) -m src.scan $(SCAN_ARGS)

figures:
	$(PYTHON) -m src.figures

status:
	@awk '/^### Step / { step = substr($$0, 5) } /^\*\*Status:\*\*/ { print step, substr($$0, 13) }' PLAN.md
