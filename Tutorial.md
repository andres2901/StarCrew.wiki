As described in the tool documentation there is two kind of input data that can be used to create the project directory an two path that the workflow can be taken. During this tutorial we're going to used both type of data input and run both type of analysis separatedly.

![Workflow](https://github.com/user-attachments/assets/62442143-dff9-4356-9706-6c9d837756cf)

## Table of content

1. [Cargo gene dynamic analysis](#1.-Cargo-gene-dynamic-analysis)
    1. [Create Project Directory](Create-Project-Directory)
2. [Enrichment analysis](#2.-Enrichment-analysis)

## 1. Cargo gene dynamic analysis

For this first example, we're going to use the dataset of elements carrying the resistance cluster for arsenic and formaldehide used during the benchmark of the wrapper that is available in the `test_data/Simple_data/` directory of the repository. However, we're going to modify some arguments that weren't modified during the benchmark to show how these specifics arguments works. Before starting remember to activate the virtual environment:

```
conda activate StarCrew
```

### Create Project Directory

Before starting let's copy this data in a different directory to avoid any issue:

```
cp -r StarCrew/test_data/Simple_data test1/
cd test1/
```

After that, let's create the Project directory. For this purpose, we're going to use the `Initialize` command in 'Simple' mode:

```
StarCrew -f Elements_nucleotide.fa -g Elements_genes.gff -gc 30 -r 40 -mg 5
```
 

## 2. Enrichment analysis

