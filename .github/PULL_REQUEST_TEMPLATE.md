## Summary

Describe the physical, numerical, or API change in this pull request.

## Verification Checklist

- [ ] `cmake --build build` succeeds without new warnings
- [ ] `ctest --test-dir build --output-on-failure` passes (`5/5` or more)
- [ ] `PYTHONPATH=python python3 -m unittest discover -s tests/python -v` passes
- [ ] Relevant documentation in `docs/` updated if public APIs or physics options changed
