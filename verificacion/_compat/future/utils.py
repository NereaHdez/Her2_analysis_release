def with_metaclass(meta, *bases):
    """Equivalente de future.utils.with_metaclass (six.with_metaclass)."""
    class metaclass(meta):
        def __new__(cls, name, this_bases, d):
            return meta(name, bases, d)
    return type.__new__(metaclass, 'temporary_class', (), {})
string_types = (str,)
integer_types = (int,)
text_type = str
binary_type = bytes
PY3 = True
PY2 = False
def iteritems(d, **kw):
    return iter(d.items(**kw))
def itervalues(d, **kw):
    return iter(d.values(**kw))
