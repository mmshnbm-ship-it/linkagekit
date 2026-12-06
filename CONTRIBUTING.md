# Contributing to linkagekit

Thanks for your interest! Bug reports, new mechanisms, docs and examples are all welcome.

## Setup

```bash
git clone https://github.com/mmshnbm-ship-it/linkagekit.git
cd linkagekit
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest
```

## Guidelines

- Open an issue first for larger changes, so we can agree on the approach.
- Add tests for new features. Kinematic results should be checked against a
  textbook example or against finite differences, as in `tests/test_fourbar.py`.
- Keep the core dependent only on NumPy. Plotting stays optional.
- Use radians internally and document units in docstrings.
- Use one focused pull request per change, with a clear description.

## Good first issues

Look for issues labelled `good first issue`, for example new examples
(a door closer, bicycle suspension or a press mechanism) or documentation
improvements.
