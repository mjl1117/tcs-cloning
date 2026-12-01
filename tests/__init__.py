"""Test package.

Present so the test modules can share paths and helpers via ``from .conftest
import ...`` — without it, pytest imports each test file as a top-level module
and the relative import fails.
"""
