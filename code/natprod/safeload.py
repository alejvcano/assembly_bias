"""Load a pickled pandas DataFrame, refusing any class outside pandas and numpy."""
import pickle
_ALLOWED = {("builtins", "slice")}
class _Safe(pickle.Unpickler):
    def find_class(self, module, name):
        if module.startswith(("pandas.", "numpy")) or (module, name) in _ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"blocked class {module}.{name}")
def load(path):
    with open(path, "rb") as f:
        return _Safe(f).load()
