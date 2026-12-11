"""Loading of the qis_fast shared library (the Fortran translation of qis behind the C interface
of capi/) and the ctypes declarations of its entry points.

The library is searched for in this order:
  1. the path in the environment variable QIS_FAST_LIB
  2. this package directory (where `python python/build.py --shared` copies it)
  3. build/ of the repository this package sits in
"""
import ctypes as ct
import os
import threading

import numpy as np

_NAME = 'qis_fast.dll' if os.name == 'nt' else 'libqis_fast.so'
_here = os.path.dirname(os.path.abspath(__file__))


class QisFastError(RuntimeError):
    """an error reported by the Fortran code (the message of its qis_error)"""


def _candidates():
    env = os.environ.get('QIS_FAST_LIB')
    if env:
        yield env
    yield os.path.join(_here, _NAME)
    yield os.path.join(_here, '..', '..', 'build', _NAME)


_lib = None
_lib_path = None
_load_error = None
for _p in _candidates():
    if os.path.exists(_p):
        try:
            _lib = ct.CDLL(os.path.abspath(_p))
            _lib_path = os.path.abspath(_p)
            break
        except OSError as e:  # wrong architecture, missing runtime ...
            _load_error = f'{_p}: {e}'
if _lib is None and _load_error is None:
    _load_error = (f'{_NAME} not found (set QIS_FAST_LIB, or build it with '
                   f'"python python/build.py --shared" in the fQuantInvestStrats repository)')

# calls are serialised: the error guard and the result store of the library are global
_lock = threading.Lock()

_i = ct.c_int
_d = ct.c_double
_pi = ct.POINTER(ct.c_int)
_pd = ct.POINTER(ct.c_double)
_s = ct.c_char_p

_SIGNATURES = {
    'qf_to_returns': [_i, _i, _pi, _pd, _i, _i, _s, _i, _i, _i, _i, _i],
    'qf_compute_ewm': [_i, _i, _pd, _i, _d, _i, _pd, _i, _pd, _i, _i, _i, _pd],
    'qf_compute_ewm_vol': [_i, _i, _pd, _i, _pd, _i, _i, _i, _pd, _i, _i, _i, _d, _i, _d, _i, _i, _i,
                           _i, _i, _pi, _pd],
    'qf_compute_ewm_covar_tensor': [_i, _i, _pd, _i, _d, _d, _i, _pd, _i, _i, _pd],
    'qf_compute_ra_perf_table': [_i, _i, _pi, _pd, _i, _s, _s, _s, _s, _s, _s, _i, _i, _i, _pi, _pd,
                                 _pd, _pi, _pi],
    'qf_backtest_model_portfolio': [_i, _i, _pi, _pd, _pd, _s, _i, _d, _i, _d, _i, _pd, _i, _d, _i,
                                    _pd, _pd, _pd, _pd, _pd, _pi],
    'qf_estimate_rolling_ewma_covar': [_i, _i, _pi, _pd, _s, _i, _s, _i, _d, _i, _i, _i, _i, _i, _i,
                                       _i, _i, _i],
    'qf_bootstrap_price_data': [_i, _i, _pd, _i, _i, _pi, _i, _i, _pd],
}

if _lib is not None:
    for _name, _args in _SIGNATURES.items():
        _f = getattr(_lib, _name)
        _f.argtypes = _args
        _f.restype = ct.c_int
    _lib.qf_last_error.argtypes = []
    _lib.qf_last_error.restype = ct.c_char_p
    _lib.qf_result_dims.argtypes = [_pi, _pi]
    _lib.qf_result_dims.restype = None
    _lib.qf_result_copy.argtypes = [_pi, _pd]
    _lib.qf_result_copy.restype = None
    _lib.qf_n_perf_stats.argtypes = []
    _lib.qf_n_perf_stats.restype = ct.c_int
    _lib.qf_version.argtypes = []
    _lib.qf_version.restype = ct.c_int


def available() -> bool:
    """True when the shared library is loaded"""
    return _lib is not None


def library_path():
    """path of the loaded shared library (None when not loaded)"""
    return _lib_path


def load_error():
    """why the library is not loaded (None when it is)"""
    return _load_error


def require():
    if _lib is None:
        raise ImportError('qis_fast library not available: ' + str(_load_error))
    return _lib


def call(name, *args, fetch_result=False):
    """call entry point name under the lock; raise QisFastError on a Fortran error. With
    fetch_result, also return the stored result as (dims, dates, values)"""
    lib = require()
    with _lock:
        rc = getattr(lib, name)(*args)
        if rc != 0:
            raise QisFastError(lib.qf_last_error().decode('utf-8', 'replace'))
        if not fetch_result:
            return None
        dims = (ct.c_int * 3)()
        nd = ct.c_int()
        lib.qf_result_dims(dims, ct.byref(nd))
        dims = tuple(dims)
        dates = np.empty(nd.value, dtype=np.int32)
        vals = np.empty(int(np.prod(dims)), dtype=np.float64)
        lib.qf_result_copy(ptr_i(dates), ptr_d(vals))
        return dims, dates, vals


def ptr_d(a: np.ndarray):
    return a.ctypes.data_as(_pd)


def ptr_i(a: np.ndarray):
    return a.ctypes.data_as(_pi)


def f64(a) -> np.ndarray:
    """float64, column-major (Fortran order) copy or view of a"""
    return np.asfortranarray(np.asarray(a, dtype=np.float64))


def i32(a) -> np.ndarray:
    return np.asfortranarray(np.asarray(a, dtype=np.int32))


def cstr(s) -> bytes:
    return ('' if s is None else str(s)).encode('ascii')
