#Part 0: Preparation
#clean workspace
rm(list=ls())
#set working directory
setwd("C:/Users/friederike.ehrhart/Documents/Inspiration/How many RD pathways")

#install.packages("RCy3")   # run once if needed, Rcy3 requires Rtools

if(!"RCy3" %in% installed.packages()){
  install.packages("BiocManager")
  BiocManager::install("RCy3")
}

library(sparqlr)
library(dplyr)
library(RCy3)

#Part 1: Querying gene/protein - pathway lists using the RD file and the sparql endpoint of WP
# 1. Pathway IDs from the GitHub file
url <- "https://github.com/wikipathways/wikipathways-database/raw/refs/heads/main/communities/RareDiseases.txt"
lines    <- readLines(url, warn = FALSE)
pathways <- unique(trimws(lines[grepl("^\\s*WP\\d+\\s*$", lines)]))

# 2. Build the query with all IDs in one VALUES block
values <- paste0('"', pathways, '"', collapse = " ")

query <- sprintf('
PREFIX dc:      <http://purl.org/dc/elements/1.1/>
PREFIX dcterms: <http://purl.org/dc/terms/>
PREFIX wp:      <http://vocabularies.wikipathways.org/wp#>
PREFIX rdfs:    <http://www.w3.org/2000/01/rdf-schema#>

SELECT DISTINCT
  ?wpid
  (STR(?titleLit) AS ?title)
  (REPLACE(STR(?nodeType), "^.*[/#]", "") AS ?type)
  (STR(?labelLit) AS ?nodeLabel)
  ?symbol
  ?ensemblId
WHERE {
  VALUES ?wpid      { %s }
  VALUES ?nodeType  { wp:GeneProduct wp:Protein }

  ?pathwayRDF a wp:Pathway ;
      dcterms:identifier ?wpid ;
      dc:title ?titleLit .

  ?node a ?nodeType ;
      dcterms:isPartOf ?pathwayRDF ;
      rdfs:label ?labelLit .

  OPTIONAL {
    ?node wp:bdbHgncSymbol ?symbolIri .
    BIND(REPLACE(STR(?symbolIri), "^.*[/#:]", "") AS ?symbol)
  }
  OPTIONAL {
    ?node wp:bdbEnsembl ?ensemblIri .
    FILTER(REGEX(STR(?ensemblIri), "(^|[/#:])ENS[GP][0-9]+$"))
    BIND(REPLACE(STR(?ensemblIri), "^.*[/#:]", "") AS ?ensemblId)
  }
}
ORDER BY ?wpid ?type ?nodeLabel
', values)

# 3. Run the query
genes <- sparql_select(
  endpoint = "https://sparql.wikipathways.org/sparql",
  query    = query
)

# 4. Inspect and save
dim(genes)
head(genes)
count(genes, type)                # how many rows per node type
n_distinct(genes$wpid)        # pathways that returned genes
setdiff(pathways, genes$wpid) # pathways with no gene nodes
n_distinct(genes$ensemblId, na.rm = TRUE)   # unique Ensembl IDs

write.table(genes, "rare_diseases_pathway_genes.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

#Part 2: Use the file to create a network in Cytoscape

cytoscapePing()   # should confirm that Cytoscape is reachable

# 1. Read the TSV and drop rows without an Ensembl ID
genes <- read.delim("rare_diseases_pathway_genes.tsv", sep = "\t", quote = "", stringsAsFactors = FALSE)|>
                      filter(!is.na(ensemblId), ensemblId != "")

# 2. Edge table: pathway (source) -> Ensembl ID (target)
edges <- genes |>
  distinct(wpid, ensemblId) |>
  transmute(source      = wpid,
            target      = ensemblId,
            interaction = "contains")

# 3. Node table
# 3a. Pathway nodes: title as node info
pathway_nodes <- genes |>
  distinct(wpid, title) |>
  transmute(id        = wpid,
            nodeClass = "pathway",
            title     = title)

# 3b. Ensembl nodes: symbol, node label and type as node info.
# An Ensembl ID can map to several symbols, labels or types, so values are collapsed.
ensembl_nodes <- genes |>
  group_by(ensemblId) |>
  summarise(symbol    = paste(sort(unique(na.omit(symbol))),    collapse = "; "),
            nodeLabel = paste(sort(unique(na.omit(nodeLabel))), collapse = "; "),
            type      = paste(sort(unique(na.omit(type))),      collapse = "; "),
            .groups = "drop") |>
  transmute(id = ensemblId, nodeClass = "ensembl", symbol, nodeLabel, type)

nodes <- bind_rows(pathway_nodes, ensembl_nodes)

# 4. Create the network in Cytoscape
createNetworkFromDataFrames(nodes   = as.data.frame(nodes),
                            edges   = as.data.frame(edges),
                            title   = "RareDiseases pathways - Ensembl IDs",
                            collection = "WikiPathways RareDiseases")

# 5. Basic styling: colour by node class, label Ensembl nodes with the gene symbol
setNodeColorMapping("nodeClass",
                    table.column.values = c("pathway", "ensembl"),
                    colors              = c("#E69F00", "#56B4E9"),
                    mapping.type        = "d")
setNodeLabelMapping("symbol")        # pathway nodes have no symbol, so they fall back to blank
layoutNetwork("force-directed")