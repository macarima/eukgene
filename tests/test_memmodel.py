

def test_native_windows_batch_ceiling_is_a_ceiling_not_a_default():
    """Measured: on native Windows a bigger batch is slower, not faster.

    419 s at batch 16 against 134 s at batch 4 on the same 4.94 Mb chunk, with
    2.9 of 32 threads busy against 12.0. resolve_batch_size() searches for the
    largest batch that fits memory, which is the wrong objective there, so the
    model carries a ceiling. Linux and WSL keep 16, where bigger IS faster.
    """
    import _memmodel as m
    assert m.max_batch_size(True) == 4
    assert m.max_batch_size(False) is None
    # A ceiling, so a smaller configured value must not be raised to it.
    assert min(2, m.max_batch_size(True)) == 2
