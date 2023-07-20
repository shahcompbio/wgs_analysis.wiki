# Preface
Suppose you want to QC some breakpoints from a pipeline, e.g. `WGS-BREKAPOINTCALLING` or [SAVANA](https://github.com/cortes-ciriano-lab/savana). You could have a file including either the adjacency (pairs of breakpoints) as one line like the `consensus_calls` file from `WGS-BREAKPOINTCALLING`, or could have a file in a strict VCF v4.2 format that has only one breakpoint per line, as in SAVANA. I'm not a judge or jury to say which way is "correct", but anyhow you could be sick and tired of parsing the files and QC'ing SVs. In this case you could use some breakpoint QC tools in `wgs_analysis` to alleviate your pain.

# Imports
Let's first import some modules
```python
import wgs_analysis.refgenome as refgenome  # no need to ask why
import wgs_analysis.utils.parser as parser  # parsing utils (duh!)
import wgs_analysis.plots.cnv as cnv  # tools to plot CN(V)s
import wgs_analysis.plots.rearrangement as rearrangement  # tools to plot breakpoints
import wgs_analysis.plots.general as general  # tools to plot "other stuff"

import pandas as pd
import matplotlib.pyplot as plt
```

## Setting genome version for `refgenome` (defaults to "hg19")
```
refgenome.set_genome_version('hg38')  # only supports hg19, hg38 (=grch38)
```

# Data
We could also use some small example data in `wgs_analysis/data/examples/`.

## ReMixT
Let's process some remixt data
```python
remixt_path = 'wgs_analysis/data/examples/example_cn.csv'
remixt = pd.read_table(remixt_path, dtype=str, low_memory=False)
merged = parser.merge_segments(remixt)  # merging remixt segments of same CNs
```

`merged` will look like:
```bash
 chromosome │ start     │ end       │ major_1 │ minor_1 ║
 9          │ 98266347  │ 98877199  │ 1       │ 1       ║
 9          │ 98877200  │ 98925273  │ 2       │ 1       ║
 9          │ 98925274  │ 99840107  │ 2       │ 2       ║
 9          │ 99840108  │ 100095831 │ 3       │ 2       ║
 9          │ 100095832 │ 100238557 │ 3       │ 1       ║
 9          │ 100238558 │ 100731125 │ 3       │ 2       ║
```

## Rearrangements (VCF v4.2)
Then let's process some SV data
```python
sv_path = 'wgs_analysis/data/examples/example.vcf'
svs = parser.parse_vcf_breakpoints(sv_path, refgenome=refgenome)
```

`svs` will look like:
```bash
 chromosome_1 │ position_1 │ strand_1 │ chromosome_2 │ position_2 │ strand_2 │ type        │ length ║
 9            │ 99896321   │ -        │ 9            │ 100589061  │ +        │ duplication │ 692740 ║
```

# Plot
Now let's QC the hell out of the rearrangements, with CN data. <br>
You can initiate as many Axes objects as you want, and even use just one Axes for all plots. But here, just for the sake of example, I initiated two Axes objects, put an ideogram (cytobands) in the first, and put the SV and CN data into the second.
```python
chromosome = '9'
start, end = 99896321, 100589061
margin = 100000
start -= margin
end += margin
fig, axes = plt.subplots(2, 1,  # init fig and axes
                         figsize=(7, 5), 
                         gridspec_kw={'height_ratios': [1, 5], 
                                      'hspace':0.5})  
ax1, ax2 = axes
ax2.set_xlim((start, end))  # customize your region of view before plotting
ax2.set_ylim((-1, 6))

general.add_cytobands_to_ax(ax1, chromosome, start, end,  # add cytobands to an Axes
                            'grch38', show_xaxis_tick_top=False) 
rearrangement.plot_sv_on_ax(ax2, svs, chromosome=chromosome,  # add SV to an Axes
                            no_sv_text=True,  # no SV annotations
                            y_diff_factor=0.7  # SV base vertical bar will take up 70% of vertical space
                           ) 
cnv.plot_merged_remixt_cn(ax2, merged,  # add CN (major and minor) to an Axes
                          chromosome=chromosome, start=start, end=end, 
                          set_yaxis=False  # inherit the y-axis ticks of the current Axes
                         )
general.add_gene_annotations(ax3, chromosome, start, end, genes=None)  # add in gene plots
# genes = None plots all genes in the region
# genes = ['INVS', 'STX13', 'ERP44'] will plot a subset of the genes in the region

fig.savefig(f'wgs_analysis/data/examples/example.vanilla_sv_cn_plot.png')
```

Then you would get the following results: <br>
![Example SV CN plot](https://github.com/soymintc/wgs_analysis/blob/master/wgs_analysis/data/examples/example.vanilla_sv_cn_plot.png)