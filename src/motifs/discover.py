import json
import subprocess

def discover(inputs, output, config, fold):
    command = ['streme', '--rna', '--p', str(inputs / 'train_positive.fa'),
               '--n', str(inputs / 'train_candidate_negative.fa'), '--oc', str(output),
               '--minw', str(config['min_width']), '--maxw', str(config['max_width']),
               '--nmotifs', str(config['motifs']), '--seed', str(config['seed'] + fold)]
    output.mkdir(parents=True, exist_ok=True)
    (output / 'command.json').write_text(json.dumps(command, indent=2))
    with (output / 'execution.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
