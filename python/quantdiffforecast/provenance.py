"""Identify saved forecast inputs independently of display labels and filenames."""
from dataclasses import fields
import hashlib
import inspect

from joblib import hash as value_hash

try:  # joblib 1.6 and later depend on the cloudpickle package
    import cloudpickle
except ImportError:  # earlier joblib releases carry their own copy
    from joblib.externals import cloudpickle

from .config import QuantDiffForecastError
from .core import ode_profile


def _callback_key(function):
    if function is None:
        return None
    try:
        source = inspect.getsource(function)
    except (OSError, TypeError):
        source = ""
    # An importable callback is pickled by name. Include its referenced globals
    # and defaults so changing a module-level rate or lookup table is visible.
    context = None
    if inspect.isfunction(function) or inspect.ismethod(function):
        context = (inspect.getclosurevars(function).globals, function.__defaults__,
                   function.__kwdefaults__)
    return hashlib.sha256(source.encode() + cloudpickle.dumps((function, context))).hexdigest()


def forecast_config(opts, data):
    """Record the configuration and the numeric input, including held-out truth."""
    params = {f.name: getattr(opts.params, f.name) for f in fields(opts.params)
              if f.name not in ("composite", "composite_name")}
    variables = {f.name: getattr(opts.vars, f.name) for f in fields(opts.vars)
                 if f.name not in ("window", "initialFcn")}
    settings = dict(params=params, variables=variables, model=_callback_key(opts.model.fc),
                    initialFcn=_callback_key(opts.vars.initialFcn), method=opts.method1,
                    noise=opts.effective_dist1(), starts=opts.numstartpoints, bootstrap=opts.B,
                    solver=ode_profile(), data=data)
    # Old fits overcounted equal-bound parameters marked free. Invalidate
    # just those saved members, leaving unaffected v2.4 configurations usable.
    if any((flag == 0) and not free for flag, free in zip(opts.params.fixed, opts.params.free_model)):
        settings["free_model"] = opts.params.free_model
    # Save separate digests so a mismatch identifies the changed input.
    return {"version": 3, **{key: value_hash(value) for key, value in settings.items()}}


def check_forecast_config(saved, expected, path):
    if not isinstance(saved, dict) or saved.get("version") != expected["version"]:
        raise QuantDiffForecastError(
            f"Unverified forecast {path}. Regenerate it with the current forecast runner.")
    changed = [key for key in expected if expected[key] != saved.get(key)]
    if changed:
        raise QuantDiffForecastError(
            f"Saved forecast {path} has different inputs ({', '.join(changed)}). "
            "Give distinct configurations distinct model.name values or regenerate the intended forecast.")
