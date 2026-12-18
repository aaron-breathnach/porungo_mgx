import argparse
import configparser
import os
from pathlib import Path
import shlex

def get_prefixes():
    prefixes = [os.path.basename(x.as_posix()).replace('_R1_001.fastq.gz', '') for x in Path('reads/raw').rglob('*_R1_001.fastq.gz')]
    return(prefixes)

def run_fastp(prefix, config, rerun=False):
    out_dir = 'reads/processed'
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)
    target = f'reads/processed/{prefix}_R1_001.fastq.gz'
    if not os.path.exists(target) or rerun:
        cmd = config['qc']['fastp'].format(prefix=prefix)
        return(cmd)

def run_metaphlan(prefix, threads, config, db_dir, rerun=False):
    directories = [f'output/metaphlan/{x}' for x in ['bt2', 'txt', 'sam', 'consensus_markers']]
    for directory in directories:
        if not os.path.exists(directory):
            os.makedirs(directory)
    targets = [
        f'output/metaphlan/bt2/{prefix}.profiled_metagenome.bt2',
        f'output/metaphlan/txt/{prefix}.profiled_metagenome.txt',
        f'output/metaphlan/sam/{prefix}.profiled_metagenome.sam',
        f'output/metaphlan/consensus_markers/{prefix}.profiled_metagenome.json.bz2'
    ]
    run = not all([os.path.exists(target) for target in targets])
    if run or rerun:
        metaphlan = config['biobakery']['metaphlan'].format(prefix=prefix, threads=threads, db_dir=shlex.quote(db_dir))
        sample2markers = config['biobakery']['sample2markers'].format(prefix=prefix, threads=threads, db_dir=shlex.quote(db_dir))
        cmd = f'{metaphlan} && {sample2markers}'
        return(cmd)

def run_workflow(workflow, prefixes, threads, config, db_dir, rerun):
    cmds = []
    if workflow == 'fastp':
        cmds = [run_fastp(x, config, rerun) for x in prefixes]
    if workflow == 'metaphlan':
        cmds = [run_metaphlan(x, threads, config, db_dir, rerun) for x in prefixes]
    with open(f'run_{workflow}.sh', 'w') as f:
        for cmd in cmds:
            if cmd != None and len(cmd) > 0:
                f.write(f'{cmd}\n')

def main():
    parser = argparse.ArgumentParser(description='Generate fastp and MetaPhlAn workflow scripts.')
    parser.add_argument('--db-dir', required=True, help='Directory holding mpa_vJan25_CHOCOPhlAnSGB_202503')
    args = parser.parse_args()
    config = configparser.ConfigParser()
    config.read('src/config.ini')
    prefixes = get_prefixes()
    run_workflow('fastp', prefixes, 4, config, args.db_dir, False)
    run_workflow('metaphlan', prefixes, 4, config, args.db_dir, False)

if __name__ == '__main__':
    main()
