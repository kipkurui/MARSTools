"""
Author: Caleb Kibet

run_fisim.py contains functions to evaluate and rank motifs based on consistency using
FISim tools, summarize and plot the results.

Requires:
    meme 4.10.0 obtainable from http://meme-suite.org/doc/download.html?man_type=web

Takes as input:
    TF name
    A motif file in MEME format
    A repository to output results

Usage:
    python run_centrimo.py <Tf_name> <chip-seq_list> <test_meme_file> >results_path>
    eg: python run_centrimo.py Cjun  <test_meme_file> >results_path>
"""

import os
import sys
import subprocess

import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt

from utils import BASE_DIR


def run_fisim(tf, meme_file, results_folder, figure=False):
    """
    Run FISim motif comparison and
    :param meme_file:
    :param tf:
    :param results_folder:
    :param figure:
    :return:
    """

    tf_path = "%s/%s" % (results_folder, tf)
    fisim_script = os.path.join(BASE_DIR, "MARSTools", "FISIM", "fisim.py")

    # Use subprocess instead of os.system for better security and error handling
    try:
        result = subprocess.run(
            [sys.executable, fisim_script, "-fileList", meme_file, "-o", f"{tf_path}.fisim", "-core", "-ID"],
            cwd=os.path.join(BASE_DIR, "MARSTools", "FISIM"),
            capture_output=True,
            text=True,
            check=True
        )
        if result.stdout:
            print(result.stdout)
    except subprocess.CalledProcessError as e:
        print(f"Error running FISIM: {e}")
        print(f"STDERR: {e.stderr}")
        raise

    fisim_df = pd.read_table(tf_path + '.fisim', index_col="Motifs")
    # Eliminate Duplicates
    fisim_df = fisim_df.drop_duplicates()
    fisim_df = fisim_df.T.drop_duplicates().T
    fisim_df.sort_values("Average", axis=0, ascending=False, inplace=True)

    fisim_df.to_csv(tf_path + ".fisim", sep="\t")
    if figure:
        plot_heatmap_fisim(tf_path + '.fisim', tf_path + '_fisim.png')
        plot_heatmap_fisim(tf_path + '.fisim', tf_path + '_fisim.eps')


def plot_heatmap_fisim(fisim_input, figure_output):
    """
    Generate a figure that depict teh ranking and the clustering of the FISIM motifs
    :param fisim:
    :return:
    """
    fisim_df = pd.read_table(fisim_input, index_col="Motifs")
    # Eliminate Duplicates
    fisim_df = fisim_df.drop_duplicates()
    fisim_df = fisim_df.T.drop_duplicates().T
    fisim_df.sort_values("Average", axis=0, ascending=False, inplace=True)
    # Use iloc instead of deprecated ix
    fisim_df = fisim_df.T.iloc[:-1].T
    cg = sns.clustermap(fisim_df, method='single', metric="euclidean", row_cluster=False, linewidths=.15)
    plt.setp(cg.ax_heatmap.yaxis.get_majorticklabels(), rotation=0)
    plt.setp(cg.ax_heatmap.xaxis.get_majorticklabels(), rotation=90)
    fig = plt.gcf()
    fig.savefig(figure_output, bbox_inches='tight')


if __name__ == '__main__':
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    tf = sys.argv[1]
    test_meme_input = sys.argv[2]
    results_path = sys.argv[3]
    figure = True
    run_fisim(tf, test_meme_input, results_path, figure)
