As described in the tool documentation, there are two types of input data that can be used to create the project directory and two paths that the workflow can take. In this tutorial, we will use both types of data input and run both types of analysis separately. To better understand the primary result files, please refer to the wiki page: [Understanding output files](https://github.com/andres2901/StarCrew/wiki/Understanding-output-files).

<img width="795" height="300" alt="Workflow (1)" src="https://github.com/user-attachments/assets/5bfc4e27-e3f4-4725-8213-43473435ae91" />

## Table of content

1. [Cargo gene dynamic analysis](#1-Cargo-gene-dynamic-analysis)
    1. [Create Project Directory](#11-Create-Project-Directory)
    2. [Identify captain gene/pseudogenes](#12-Identify-captain-genepseudogenes)
    3. [Clustering](#13-Clustering)
    4. [Captain phylogenetic tree per cluster](#14-Captain-phylogenetic-tree-per-cluster)
    5. [Characterization of Clusters](#15-Characterization-of-Clusters)
    6. [(Optional) Orthogroups Annotation](#16-Optional-Orthogroups-Annotation)
2. [Enrichment analysis](#2-Enrichment-analysis)
    1. [Create Project Directory](#21-Create-Project-Directory)
    2. [Gene Homogenization](#22-Gene-Homogenization)
    3. [Identify captain gene/pseudogenes](#23-Identify-captain-genepseudogenes)
    4. [Identify Enriched orthogroups in *Tardis* h1](#24-Identify-Enriched-orthogroups-in-Tardis-h1)
    5. [(Optional) Orthogroups Annotation](#25-Optional-Orthogroups-Annotation)

## 1. Cargo gene dynamic analysis

For this first example, we will use a dataset of elements carrying resistance clusters for arsenic and formaldehyde (*ssf* gene cluster). This data was used during the wrapper benchmark and is available in the `test_data/Simple_data/` directory of the repository.

We will modify some arguments that were kept as default during the benchmark to demonstrate how these specific settings work. Before starting, remember to activate the virtual environment:

```
conda activate StarCrew
```

### 1.1. Create Project Directory

First, let's copy the test data into a new directory to keep the original files intact:

```
cp -r StarCrew/test_data/Simple_data test1/
cd test1/
```

Next, we will initialize the project directory. For this purpose, we will use the 'Initialize' command in **Simple** mode:

```
StarCrew Initialize -f Elements.fa -g Elements.gff -gc 30 -r 40 -mg 5
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running Initialize command with the following parameters:
  Fasta file:                      Elements.fa
  Mode:                            Simple
  Minimum GC (%):                  30
  Maximum RIP-like signal (%):     40
  Minimum gene content:            5
  Output directory:                WorkingDirectory
  GFF file/path:                   Elements.gff
  Starfish boundaries file:        
  Starfish captains file:          
  Starfish separator:              _
  Metadata file:                   
  Threads:                         24
  Overwrite previous run:          false

...
  [YYYY-MM-DD HH:MM:SS] '0' elements removed based on GC content.
...
  [YYYY-MM-DD HH:MM:SS] '1' elements removed based on RIP-like signal.
...
  [YYYY-MM-DD HH:MM:SS] Processing '46' elements with at least '5' genes.
...
  [YYYY-MM-DD HH:MM:SS] -> Process complete.
```

### 1.2. Identify captain gene/pseudogenes

While it is not strictly required to identify "captain" genes before running the 'SyntenyClustering' command, it is highly recommended. Doing so provides two major benefits: 

1) Reduced Runtime of SyntenyClustering by filtering out elements that lack a suitable captain. These elements would otherwise be removed later (before the ClusterCharacterization step) anyway. 
2) Increased Robustness: It ensures ClusterCharacterization is more reliable. By filtering early, you maintain the recommended graph subcluster structure rather than falling back on hierarchical tree subclusters, which occurs when elements are removed after clustering has already been performed.

For this first use of the 'CaptainIdentification' command, we only need to identify captains and remove unsuitable elements. Use the following command:

```
StarCrew CaptainIdentification -w WorkingDirectory 
```

> [!NOTE]
> The default name for the project directory created by 'Initialize' is `WorkingDirectory/`. If you chose a different name during initialization, please modify the respective arguments in the following commands to match your directory name.

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running CaptainIdentification command with the following parameters:
  Working directory:               WorkingDirectory
  Mode:                            AllID
  Minimum captain length (aa):     250
  Confidence level:                2
  Range (kb):                      10
  Minimum cluster size:            4
  Threads:                         1
  Overwrite previous run:          false

...
[YYYY-MM-DD HH:MM:SS] WARNING: Not all elements have an identifiable captain. Searching for pseudogenes...
[YYYY-MM-DD HH:MM:SS] WARNING: Element '0000b' has no identifiable captain pseudogene. It will be removed.
Progress YYYY-MM-DD HH:MM:SS : [########--------------------------------] 20%[YYYY-MM-DD HH:MM:SS] WARNING: Element '0000k' has no identifiable captain pseudogene. It will be removed.
Progress YYYY-MM-DD HH:MM:SS : [################------------------------] 40%[YYYY-MM-DD HH:MM:SS] WARNING: Element '0000e' has no identifiable captain pseudogene. It will be removed.
Progress YYYY-MM-DD HH:MM:SS : [########################----------------] 60%[YYYY-MM-DD HH:MM:SS] WARNING: Element '0000a' has no identifiable captain pseudogene. It will be removed.
Progress YYYY-MM-DD HH:MM:SS : [########################################] 100%
  [YYYY-MM-DD HH:MM:SS] Removing captainless elements from the final dataset...
[YYYY-MM-DD HH:MM:SS] WARNING: Elements have been removed from the dataset. Please check.
...
[YYYY-MM-DD HH:MM:SS] Finished.
```

### 1.3. Clustering

Now that we have removed elements without suitable captains, we can proceed with clustering based on collinear regions. For this step, we will use the following command, which matches one of the parameter configuration used during the tool's benchmark:

```
StarCrew SyntenyClustering -w WorkingDirectory -a 3 -e 0.01 --captainInfo
```

> [!NOTE]
> It is highly recommended to use the '--captainInfo' flag. This significantly reduces runtime in the next step by skipping the redundant identification of captain genes/pseudogenes and proceeding directly to the phylogenetic analysis of the captains.

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running SyntenyClustering command with the following parameters:
  Working directory:               WorkingDirectory
  Mode:                            FilterMetric
  Minimum anchor points:           3
  Maximum gaps:                    8
  E-value threshold:               0.01
  Minimum nodes (spectral):        4
  Minimum sub-cluster size:        2
  Modularity threshold:            0.02
  Threads:                         8
  Pre-clustering:                  false
  Captain information:             true
  Overwrite previous run:          false
  Skip syntenet:                   false

...
  [YYYY-MM-DD HH:MM:SS] Metadata: false
...
[YYYY-MM-DD HH:MM:SS] Step 4: Summarizing syntenet results in 'FilterMetric' mode.
...
  [YYYY-MM-DD HH:MM:SS] Filtering results using metric threshold '6'...
...
[YYYY-MM-DD HH:MM:SS] Synteny and clustering analysis finished.
```

Three clusters should have been identified.

### 1.4. Captain phylogenetic tree per cluster

Now that the clusters are defined, we must generate the captain phylogenetic trees required for the 'ClusterCharacterization' command. For this step, we will use the 'CaptainIdentification' command in a different mode:

```
StarCrew CaptainIdentification -w WorkingDirectory -m Cluster
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running CaptainIdentification command with the following parameters:
  Working directory:               WorkingDirectory
  Mode:                            Cluster
  Minimum captain length (aa):     250
  Confidence level:                2
  Range (kb):                      10
  Minimum cluster size:            4
  Threads:                         1
  Overwrite previous run:          false

[YYYY-MM-DD HH:MM:SS] Checking arguments and input files...
[YYYY-MM-DD HH:MM:SS] Analyzing '2' clusters.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0001'.
...
[YYYY-MM-DD HH:MM:SS] Previous run data found. Steps 1, 2, and 3 will be skipped.
...
[YYYY-MM-DD HH:MM:SS] Successful run. Storing cluster 'Cluster0001' for further analysis.
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0001' finished.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0002'.
...
[YYYY-MM-DD HH:MM:SS] Previous run data found. Steps 1, 2, and 3 will be skipped.
...
[YYYY-MM-DD HH:MM:SS] Successful run. Storing cluster 'Cluster0002' for further analysis.
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0002' finished.

[YYYY-MM-DD HH:MM:SS] All clusters have been analyzed.
```

### 1.5. Characterization of Clusters

The next step is to characterize the clusters as specified in the tool documentation. Note that this command will only process clusters that possess a valid captain phylogenetic tree; therefore, it is crucial to verify the logs from the previous step before proceeding.
In this example, to visualize the movement of small genes within the arsenic resistance gene cluster, we will reduce the thresholds for nucleotide synteny visualization. Use the following command:

```
StarCrew ClusterCharacterization -w WorkingDirectory -l 200 -i 60
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running ClusterCharacterization command with the following parameters:
  Working directory:               WorkingDirectory
  Minimum alignment length:        200
  Minimum identity (%):            60
  Threads:                         8
  Overwrite previous run:          false
  Skip OrthoFinder:                false

[YYYY-MM-DD HH:MM:SS] Checking arguments and input files...
[YYYY-MM-DD HH:MM:SS] Analyzing '2' clusters.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0001'.
...
[YYYY-MM-DD HH:MM:SS] Step 3: Running cluster characterization...
...
  [YYYY-MM-DD HH:MM:SS] Analyzing 1 top-level cluster(s)...
...
  [YYYY-MM-DD HH:MM:SS] Analyzing 3 subcluster(s) (user-defined)...
  [YYYY-MM-DD HH:MM:SS] Analyzing Captain vs Cargo discordance...
  [YYYY-MM-DD HH:MM:SS] 11 discordant element(s) identified.
...
  [YYYY-MM-DD HH:MM:SS] Core genes identified. Processing...
...
  [YYYY-MM-DD HH:MM:SS] Shared accesory genes identified. Processing...
  [YYYY-MM-DD HH:MM:SS] Subcluster accesory genes identified. Processing...
...
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0001' complete.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0002'.
...
[YYYY-MM-DD HH:MM:SS] Step 3: Running cluster characterization...
...
  [YYYY-MM-DD HH:MM:SS] Analyzing 1 top-level cluster(s)...
...
  [YYYY-MM-DD HH:MM:SS] Analyzing Captain vs Cargo discordance...
  [YYYY-MM-DD HH:MM:SS] 6 discordant element(s) identified.
...
  [YYYY-MM-DD HH:MM:SS] Core genes identified. Processing...
...
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0002' complete.

[YYYY-MM-DD HH:MM:SS] All clusters have been analyzed.
```

### 1.6. (Optional) Orthogroups Annotation

If you configured the wrapper to include annotation databases, you can proceed with this step. In this example, we expect to see the annotation of genes previously reported as part of an arsenic resistance gene cluster in **Cluster0001**, as well as four genes previously reported as part of the ssf gene cluster in **Cluster0002**. To perform the annotation, use the following command:

```
StarCrew OrthogroupsAnnotation -w WorkingDirectory/ -m Core
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running OrthogroupsAnnotation command with the following parameters:
  Working directory:               WorkingDirectory/
  Mode:                            Core
  Foldseek database:               afdb_swissprot
  Threads:                         8
  Overwrite previous run:          false

[YYYY-MM-DD HH:MM:SS] Checking arguments and input files...
[YYYY-MM-DD HH:MM:SS] Analyzing '2' clusters.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0001'.
...
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0001' complete.

[YYYY-MM-DD HH:MM:SS] Analyzing cluster 'Cluster0002'.
...
[YYYY-MM-DD HH:MM:SS] Cluster 'Cluster0002' complete.

[YYYY-MM-DD HH:MM:SS] All clusters have been analyzed.
```

## 2. Enrichment analysis

For this analysis, we created a subset of elements found in 13 reference-quality *A. fumigatus* assemblies, derived from the high-confidence set identified by [Gluck-Thaler et al. 2024](https://journals.asm.org/doi/10.1128/mbio.01092-25). This subset was specifically created to simulate an enrichment result identified during the wrapper's case study.

### 2.1. Create Project Directory

Before starting, copy the data into a new directory to keep the original files intact:

```
cp -r StarCrew/test_data/Starfish_data test2/
cd test2/
tar -xzvf GFF3.tar.gz #Uncompress GFF3 directory
# Create a mapping file of genome names to GFF paths
realpath GFF3/* | perl -pe 's/^(.+?([^\/]+?).gff3)$/\2\t\1/' > ome2gff.txt
```

In this step, we will use the 'Starfish' mode of the 'Initialize' command. We will also include the required metadata file needed for the enrichment mode of the 'OrthogroupsOverrepresentation' command:

```
StarCrew Initialize -f Aspfum.elements.fna -g ome2gff.txt -mg 5 -m Starfish -b Aspfum.elements.feat -c Aspfum_tyr.filt_intersect.fas -M Metadata.csv
```

> [!NOTE]
> If you check the FASTA file containing the element nucleotide sequences, you will notice that the headers do not include the `|+` or `|-` characters. As mentioned in the documentation, these characters must be removed to ensure a successful run.

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running Initialize command with the following parameters:
  Fasta file:                      Aspfum.elements.fna
  Mode:                            Starfish
  Minimum GC (%):                  0
  Maximum RIP-like signal (%):     100
  Minimum gene content:            5
  Output directory:                WorkingDirectory
  GFF file/path:                   ome2gff.txt
  Starfish boundaries file:        Aspfum.elements.feat
  Starfish captains file:          Aspfum_tyr.filt_intersect.fas
  Starfish separator:              _
  Metadata file:                   Metadata.csv
  Threads:                         24
  Overwrite previous run:          false

...
[YYYY-MM-DD HH:MM:SS] Step 2: Skipping GC and RIP filtering.
...
[YYYY-MM-DD HH:MM:SS] Step 4: Processing input files in 'Starfish' mode.
  [YYYY-MM-DD HH:MM:SS] Processing '40' elements.
...
  [YYYY-MM-DD HH:MM:SS] Processing '40' elements with at least '5' genes.
...
  [YYYY-MM-DD HH:MM:SS] -> Process complete.
```
### 2.2. Gene Homogenization

To improve the identification of overrepresented genes, it better to standardized the dataset gene models. Use the following command:

```
StarCrew GeneHomogenization -w WorkingDirectory/
```

> [!NOTE]
> The default name for the project directory created by 'Initialize' is `WorkingDirectory/`. If you chose a different name during initialization, please modify the respective arguments in the following commands to match your directory name.

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running GeneHomogenization command with the following parameters:
  Working directory:               WorkingDirectory/
  Threads:                         8
  Overwrite previous run:          false

...
  [YYYY-MM-DD HH:MM:SS] Running BLASTN for 40 elements...
...
  [YYYY-MM-DD HH:MM:SS] Running liftoff for 32 elements...
...
  [YYYY-MM-DD HH:MM:SS] Organizing annotation data for '32' elements.
...
[YYYY-MM-DD HH:MM:SS] GeneHomogenization finished.
```

### 2.3. Identify captain gene

In this step, we will identify the captain genes so that their corresponding proteins can be filtered out during the statistical analysis. Use the following command:

```
StarCrew CaptainIdentification -w WorkingDirectory/ -m FullAll -t 4
```

> [!WARNING]
> Preliminary testing indicates that MACSE may fail when processing large or "noisy" datasets. In this context, noisy refers to datasets with a high diversity of captains originated from different families or navis. If this applies to your dataset, please avoid using the 'FullAll' mode and instead use 'AllID' mode. Note that while MACSE should successfully generate an alignment in this mode, it may take several minutes to complete.

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running CaptainIdentification command with the following parameters:
  Working directory:               WorkingDirectory/
  Mode:                            FullAll
  Minimum captain length (aa):     250
  Confidence level:                2
  Range (kb):                      10
  Minimum cluster size:            4
  Threads:                         4
  Overwrite previous run:          false

...
[YYYY-MM-DD HH:MM:SS] Step 3: Searching for captain pseudogenes...
[YYYY-MM-DD HH:MM:SS] WARNING: Not all elements have an identifiable captain. Searching for pseudogenes...
Progress YYYY-MM-DD HH:MM:SS : [########################################] 100%
...
[YYYY-MM-DD HH:MM:SS] Finished.
```

### 2.4. Identify Enriched orthogroups in *Tardis*

For the enrichment tutorial, I selected the *Tardis* navis because it has the highest number of representatives in this subset. This selection will allow us to obtain results similar to those produced during the wrapper case study tests. To run the enrichment analysis, use the following command:

```
StarCrew OrthogroupsOverrepresentation -w WorkingDirectory -m Enrichment -n navis -v Tardis
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running OrthogroupsOverrepresentation command with the following parameters:
  Working directory:               WorkingDirectory
  Mode:                            Enrichment
  DIAMOND score matrix:            BLOSUM62
  Fence coefficient (Outliers):    1.5
  Count mode (Outliers):           Gene
  Metadata column (Enrichment):    navis
  Target value (Enrichment):       Tardis
  p-value (Enrichment):            0.05
  Multiple testing correction:     bonferroni
  Threads:                         8
  Overwrite previous run:          false
  Skip OrthoFinder:                false

...
[YYYY-MM-DD HH:MM:SS] '8' elements are in the ingroup for enrichment analysis.
...
  [YYYY-MM-DD HH:MM:SS] Processing data in 'Enrichment' mode...
  [YYYY-MM-DD HH:MM:SS] Enriched orthogroups identified.
  [YYYY-MM-DD HH:MM:SS] Done.
...
[YYYY-MM-DD HH:MM:SS] OrthogroupsOverrepresentation finished.
```

> [!NOTE]
> Because this is a small dataset, not all orthogroups identified as overrepresented in the original paper will be recovered in this tutorial. In this specific case, 16 orthogroups are expected to be identified as overrepresented.

### 2.5. (Optional) Orthogroups Annotation

If you configured the wrapper to include annotation databases, you can proceed with this step. As noted in the original paper, the functional annotation of these genes is a challenging task. In this case, we expect to obtain domain information from InterProScan and HHblits for four orthogroups, and structural information from Foldseek for five orthogroups. To run the orthogroup annotation, use the following command:

```
StarCrew OrthogroupsAnnotation -w WorkingDirectory/ -m Overrepresented
```

If the run is successful, a log similar to the one below should appear in your terminal (abbreviated for clarity):

```
Running OrthogroupsAnnotation command with the following parameters:
  Working directory:               WorkingDirectory/
  Mode:                            Overrepresented
  Foldseek database:               afdb_swissprot
  Threads:                         8
  Overwrite previous run:          false

[YYYY-MM-DD HH:MM:SS] Checking arguments and input files...
...
[YYYY-MM-DD HH:MM:SS] Annotation finished.
```