"""Keep the shape, counts and identifiers exact in a portable optical replay."""


def check(actual, record, units, *, floats=0.0, key=None):
    """units maps only rounded signal names to errors in stored integer units."""
    assert type(actual) is type(record), key
    if isinstance(record, dict):
        assert actual.keys() == record.keys(), key
        for field in record:
            check(actual[field], record[field], units, floats=floats, key=field)
    elif isinstance(record, list):
        assert len(actual) == len(record), key
        for value, target in zip(actual, record):
            check(value, target, units, floats=floats, key=key)
    elif type(record) is int and key in units:
        assert abs(record - actual) <= units[key], (key, actual, record)
    elif type(record) is float:
        assert abs(record - actual) <= floats, (key, actual, record)
    else:
        assert actual == record, (key, actual, record)
