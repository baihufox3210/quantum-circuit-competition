"""Build and erase an all-zero predicate on an unchanged register."""

import kickmix as km


def zero_flag(builder: km.CircuitBuilder, value: km.array, target: km.q,
              workspace: km.array, *, erase: bool = False) -> None:
    """Compute or measure away the final conjunction of inverted bits.

    The workspace is supplied by the caller. With fresh workspace, use
    `prepare_zero_flag` first and `release_zero_flag` after this operation.
    """
    left = workspace[-1] if len(workspace) else value[0]
    operation = builder.del_and if erase else builder.init_and
    operation(left, value[-1], target)


def prepare_zero_flag(builder: km.CircuitBuilder, value: km.array) -> km.array:
    """Negate the input and compute its conjunction up to the last bit."""
    builder.x(value)
    workspace = builder.alloc_qubits(len(value) - 2)
    for left, right, dest in zip([value[0], *workspace], value[1:], workspace):
        builder.init_and(left, right, dest)
    return workspace


def release_zero_flag(builder: km.CircuitBuilder, value: km.array, workspace: km.array) -> None:
    """Erase the intermediate conjunctions and restore the input."""
    for i in reversed(range(len(workspace))):
        left = workspace[i - 1] if i else value[0]
        builder.del_and(left, value[i + 1], workspace[i])
    builder.free(workspace)
    builder.x(value)
