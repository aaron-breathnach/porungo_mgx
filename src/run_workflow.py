import configparser
import os
from pathlib import Path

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

def run_metabat2(prefix, threads, mem, config, rerun):
    mag_wf = config['mag_wf']
    out_dir = f'output/metabat/{prefix}'
    targets = [f'{out_dir}/{x}' for x in ['final.contigs.fa', 'contig_depths.txt', 'bins']]
    reads = [f'reads/processed/{prefix}_R{x}_001.clean_{x}.fastq.gz' for x in ['1', '2']]
    cmds = []
    intermediate_files = []
    ## run assembly
    if not os.path.exists(targets[0]):
        megahit = mag_wf['megahit'].format(prefix=prefix, out_dir=out_dir, mem=mem, threads=threads)
        cmds.append(megahit)
        intermediate_files.extend(['checkpoints.txt', 'done', 'intermediate_contigs', 'log', 'options.json'])
    ## run alignment
    if  not os.path.exists(targets[1]) or rerun:
        tmp_dir = f'{out_dir}/tmp'
        if not os.path.exists(tmp_dir):
            mkdir = mag_wf['mkdir'].format(tmp_dir=tmp_dir)
            cmds.append(mkdir)
        if not os.path.exists(f'{out_dir}/final.contigs.1.bt2'):
            bowtie2_build = mag_wf['bowtie2_build'].format(out_dir=out_dir)
            cmds.append(bowtie2_build)
        if not os.path.exists(f'{tmp_dir}/final.contigs.sam'):
            bowtie2 = mag_wf['bowtie2'].format(out_dir=out_dir, r1=reads[0], r2=reads[1], threads=threads)
            cmds.append(bowtie2)
        if not os.path.exists(f'{tmp_dir}/final.contigs.bam'):
            samtools = mag_wf['samtools'].format(out_dir=out_dir, threads=threads)
            cmds.append(samtools)
        jgi_summarize_bam_contig_depths = mag_wf['jgi_summarize_bam_contig_depths'].format(out_dir=out_dir)
        cmds.append(jgi_summarize_bam_contig_depths)
        intermediate_files.append('tmp')
    ## run metabat
    if not os.path.exists(targets[2]):
        metabat = mag_wf['metabat2'].format(out_dir=out_dir, threads=threads)
        cmds.append(metabat)
    if len(intermediate_files) > 0:
        intermediate_files = ' '.join([f'{out_dir}/{x}' for x in intermediate_files])
        rm = mag_wf['rm'].format(intermediate_files=intermediate_files)
        cmds.append(rm)
    cmd = ' && '.join(cmds)
    return cmd

def run_checkm(config, threads):
    target = 'output/checkm2/quality_report.tsv'
    if not os.path.exists(target):
        os.system(config['mag_wf']['copy_bins'])
        cmd = config['mag_wf']['checkm2'].format(threads=threads)
        return(cmd)

def run_gtdbtk(config, threads):
    cmd_1 = config['mag_wf']['make_gtdbtk_batchfile']
    cmd_2 = config['mag_wf']['gtdbtk'].format(threads=threads)
    cmd = f'{cmd_1} && {cmd_2}'
    return(cmd)

def run_metaphlan(prefix, threads, config, rerun=False):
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
        metaphlan = config['biobakery']['metaphlan'].format(prefix=prefix, threads=threads)
        sample2markers = config['biobakery']['sample2markers'].format(prefix=prefix, threads=threads)
        cmd = f'{metaphlan} && {sample2markers}'
        return(cmd)

def run_humann(prefix, threads, config, rerun=False):
    extensions = ['genefamilies.tsv',  'pathabundance.tsv',  'pathcoverage.tsv']
    targets = [f'output/humann/{prefix}_{ext}' for ext in extensions]
    run = not all([os.path.exists(target) for target in targets])
    if run or rerun:
        out_dir = 'output/humann'
        if not os.path.exists(out_dir):
            os.makedirs(out_dir)
        cmd_1 = config['biobakery']['cat'].format(prefix=prefix)
        cmd_2 = config['biobakery']['humann'].format(prefix=prefix, threads=threads)
        cmd_3 = config['biobakery']['rm'].format(prefix=prefix)
        cmd = f'{cmd_1} && {cmd_2} && {cmd_3}'
        return(cmd)

def run_workflow(workflow, prefixes, threads, config, rerun):
    cmds = []
    if workflow == 'fastp':
        cmds = [run_fastp(x, config, rerun) for x in prefixes]
    if workflow == 'metaphlan':
        cmds = [run_metaphlan(x, threads, config, rerun) for x in prefixes]
    if workflow == 'humann':
        cmds = [run_humann(x, threads, config, rerun) for x in prefixes]
    if workflow == 'metabat2':
        cmds = [run_metabat2(x, threads, 128000, config, rerun) for x in prefixes]
    with open(f'run_{workflow}.sh', 'w') as f:
        for cmd in cmds:
            if cmd != None and len(cmd) > 0:
                f.write(f'{cmd}\n')

def main(rerun=False):
    config = configparser.ConfigParser()
    config.read('src/config.ini')
    prefixes = get_prefixes()
    run_workflow('fastp', prefixes, 4, config, rerun)
    run_workflow('metaphlan', prefixes, 4, config, rerun)
    run_workflow('humann', prefixes, 4, config, rerun)

main()

#if __name__ == '__main__':
#    main(threads=args.threads, cfg=args.cfg, rerun=args.rerun)
