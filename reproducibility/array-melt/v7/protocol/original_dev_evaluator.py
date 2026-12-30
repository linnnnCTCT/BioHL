"""Score a complete prediction file on fit or dev after inference has finished."""
import argparse
import csv
import json
import math
from pathlib import Path
from metrics import score

ROOT = Path(__file__).resolve().parent


def read_values(path, fields):
    values = {}
    with open(path, newline='', encoding='utf-8') as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != fields:
            raise ValueError('column names or order do not match')
        for row in reader:
            if len(row) != len(fields) or not row[0] or row[0] in values:
                raise ValueError('missing, duplicate or malformed record')
            numbers = tuple(map(float, row[1:]))
            if not all(map(math.isfinite, numbers)):
                raise ValueError('nonfinite number')
            values[row[0]] = numbers
    if not values:
        raise ValueError('empty data')
    return values


def aligned(target, prediction):
    if target.keys() != prediction.keys():
        raise ValueError('ids must match the complete selected set')
    return [target[k][0] for k in target], [prediction[k][0] for k in target]


def evaluate(part, path):
    contract = json.loads((ROOT / 'contract.json').read_text())
    truth = read_values(ROOT / (part + '_labels.csv'), contract['feedback'])
    if len(truth) != contract[part + '_rows']:
        raise ValueError('wrong label count')
    return score(*aligned(truth, read_values(path, contract['prediction_csv'])))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('partition', choices=['fit', 'dev'])
    parser.add_argument('predictions')
    args = parser.parse_args()
    print(json.dumps(evaluate(args.partition, args.predictions), allow_nan=False))
