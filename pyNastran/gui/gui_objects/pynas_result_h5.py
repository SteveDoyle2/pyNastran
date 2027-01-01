"""Compatibility re-export of ``pyNastran.op2.tools.results.result_h5``."""
from pyNastran.op2.tools.results.result_h5 import (  # noqa: F401
    decode_str,
    attr_str,
    attr_opt_int,
    _encode_json_value,
    _decode_json_value,
    dumps_tagged,
    loads_tagged,
    write_ndarray,
    read_ndarray,
    _SKIP_OP2_ATTRS,
    write_op2_case_h5,
    load_op2_case_h5,
    write_vector_common_h5,
    restore_vector_common_h5,
)
