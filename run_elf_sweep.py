#!/usr/bin/env python3
"""Run the compiled Chaste test once per population and seed; plot final counts."""
import argparse
import csv
import os
from pathlib import Path
import statistics
import subprocess
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path, help='Compiled Chaste test executable')
    parser.add_argument('--counts', nargs='+', type=int, default=[5,10,20,40,60,80,100,120,160,200])
    parser.add_argument('--seeds', nargs='+', type=int, default=[42])
    parser.add_argument('--layout', choices=['Circular','Crossed'], default='Circular')
    parser.add_argument('--output', type=Path, default=Path('elf_sweep_results'))
    args = parser.parse_args()
    if min(args.counts) <= 0 or min(args.seeds) < 0:
        parser.error('Counts must be positive and seeds nonnegative')
    executable = args.executable.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    root = output / 'chaste_output'
    root.mkdir(exist_ok=True)
    rows = []
    with (output / 'sweep_results.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['num_elves','seed','layout','total_presents'])
        for n in sorted(set(args.counts)):
            for seed in sorted(set(args.seeds)):
                env = dict(os.environ, CHASTE_TEST_OUTPUT=str(root), ELF_COUNT=str(n),
                           ELF_SEED=str(seed), ELF_CROSSED=str(int(args.layout == 'Crossed')))
                path = root / 'ElfWorkshopSweep' / args.layout / f'N_{n}' / f'seed_{seed}' / "results_from_time_0" / 'present_counts.csv'
                path.unlink(missing_ok=True)
                log = output / f'{args.layout}_N{n}_seed{seed}.log'
                print(f'Running {n} elves, seed {seed}...', flush=True)
                with log.open('w') as stream:
                    result = subprocess.run([str(executable)], env=env, stdout=stream, stderr=subprocess.STDOUT)
                if result.returncode:
                    raise RuntimeError(f'Chaste failed; see {log}')
                with path.open(newline='') as stream:
                    records = list(csv.DictReader(stream))
                if not records or abs(float(records[-1]['time']) - 200.0) > 1e-6:
                    raise RuntimeError(f'Missing final time 200 in {path}')
                total = int(records[-1]['cumulative_count'])
                rows.append((n, seed, total))
                writer.writerow([n, seed, args.layout, total])
                f.flush()
                print(f'  {total} presents', flush=True)
    counts = sorted({r[0] for r in rows})
    groups = [[r[2] for r in rows if r[0] == n] for n in counts]
    means = [statistics.mean(g) for g in groups]
    sd = [statistics.stdev(g) if len(g)>1 else 0 for g in groups]
    fig, ax = plt.subplots(figsize=(8,5))
    ax.errorbar(counts, means, yerr=sd if len(set(args.seeds))>1 else None, marker='o', capsize=4)
    ax.set(xlabel='Number of elves', ylabel='Total presents produced by t = 200', title=f'Santa\'s workshop: {args.layout.lower()} layout')
    ax.set_ylim(bottom=0)
    ax.grid(alpha=.25)
    fig.tight_layout()
    fig.savefig(output / 'elf_productivity.png', dpi=200)
    fig.savefig(output / 'elf_productivity.svg')
    print(f'Results saved to {output}')

if __name__ == '__main__':
    main()
