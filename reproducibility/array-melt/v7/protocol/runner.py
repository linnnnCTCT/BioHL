"""Input-only runner. Keep labels and scoring outside the submitted module."""
import csv
import importlib.util
import math
import numbers
from pathlib import Path
import sys
sys.dont_write_bytecode = True


def inputs(path):
    with open(path, newline='', encoding='utf-8') as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != ['id', 'sequence', 'structure']:
            raise ValueError('wrong input header')
        seen = set()
        for line, row in enumerate(reader, 2):
            if len(row) != 3:
                raise ValueError(f'wrong width on line {line}')
            key, seq, struct = row
            if not key or key in seen:
                raise ValueError(f'invalid or duplicate id on line {line}')
            seen.add(key)
            if not seq or len(seq) != len(struct) or set(seq) - set('ACGT'):
                raise ValueError(f'wrong sequence or length on line {line}')
            depth = 0
            for c in struct:
                if c not in '.()':
                    raise ValueError(f'unknown symbol on line {line}')
                depth += (c == '(') - (c == ')')
                if depth < 0:
                    raise ValueError(f'unpaired closing bracket on line {line}')
            if depth:
                raise ValueError(f'unpaired opening bracket on line {line}')
            yield key, seq, struct
        if not seen:
            raise ValueError('empty file')


def emit(predict, rows, output):
    records = []
    for i, (key, sequence, structure) in enumerate(rows):
        value = predict(sequence, structure)
        if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(float(value)):
            raise ValueError(f'prediction {i} must be a finite real scalar')
        records.append([key, repr(float(value))])
    with open(output, 'x', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['id', 'dg37'])
        writer.writerows(records)


def load_model(directory):
    root = Path(directory).resolve(strict=True)
    sys.path.insert(0, str(root))
    spec = importlib.util.spec_from_file_location('model', root / 'model.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules['model'] = module
    spec.loader.exec_module(module)
    fn = module.load(str(root))
    if not callable(fn):
        raise TypeError('load must return a callable')
    return fn


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit('python runner.py SUBMISSION INPUT.csv NEW_OUTPUT.csv')
    emit(load_model(sys.argv[1]), inputs(sys.argv[2]), sys.argv[3])
