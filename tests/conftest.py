"""Make the Python reference modules under tools/ importable in the tests (tools/optics, tools/closures)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
