"""Compare regenerated tables with the frozen historical reproduction."""
from validate import validate

if __name__ == '__main__':
    print(f"Validated {len(validate()['tables'])} manuscript tables.")
