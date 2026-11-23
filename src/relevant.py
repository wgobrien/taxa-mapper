import pandas as pd

if __name__ == '__main__':
    df = pd.read_csv('results/predictions.txt', sep='\t', header=None)
    vcs = df[1].value_counts()
    vcs = vcs[vcs.argsort()[::-1]]
    print(vcs)
    vcs.to_csv("genome_counts.txt", header=False, index=False)
    vcs.index.str.extract(r'_(\d+)$').to_csv("relevant_genomes.txt", header=False, index=False)
