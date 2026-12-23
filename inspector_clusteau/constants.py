"""Endpoints, field names and controlled vocabulary for NCBI Pathogen Detection."""

from __future__ import annotations

PD_RESULTS = "https://ftp.ncbi.nlm.nih.gov/pathogen/Results"

#: Generic client name. Deliberately carries no personal contact details.
USER_AGENT = "inspector-clusteau/2.0 (NCBI Pathogen Detection comparative tool)"

#: Values PD uses to mean "no data".
NULLS = frozenset({"", "NULL", "null", "-", "NA", "N/A"})

#: Isolate metadata reported per relative, spelled as in PD's amr.metadata.tsv.
META_FIELDS = (
    "target_acc", "asm_acc", "biosample_acc", "bioproject_acc",
    "scientific_name", "strain", "serovar", "collection_date",
    "geo_loc_name", "host", "host_disease", "isolation_source",
    "epi_type", "source_type", "outbreak", "collected_by", "sra_center",
    "minsame", "mindiff",
    "asm_level", "asm_stats_length_bp", "asm_stats_n_contig",
    "asm_stats_contig_n50",
    "number_drugs_resistant", "number_drugs_intermediate",
    "number_drugs_susceptible", "number_drugs_tested",
    "number_amr_genes", "number_core_amr_genes",
    "AMR_genotypes", "AMR_genotypes_core", "stress_genotypes",
    "virulence_genotypes", "AST_phenotypes", "computed_types",
    "amrfinder_version", "refgene_db_version",
)

#: Metadata fields summarised in the report's narrative section.
SUMMARY_FIELDS = (
    "scientific_name", "serovar", "collection_date", "geo_loc_name",
    "host", "host_disease", "isolation_source", "epi_type",
    "source_type", "collected_by", "outbreak",
)

# AST phenotype vocabulary used by Pathogen Detection.
RESISTANT = frozenset({"R"})
INTERMEDIATE = frozenset({"I", "SSD"})
SUSCEPTIBLE = frozenset({"S"})

#: AMRFinderPlus element types that can be compared.
#: What `--element-types` accepts. AMR, STRESS and VIRULENCE are
#: AMRFinderPlus types; the rest are its STRESS subtypes, selectable on
#: their own so biocide resistance can be compared without dragging in
#: metal, heat and acid tolerance.
ELEMENT_TYPES = ("AMR", "BIOCIDE", "STRESS", "VIRULENCE", "METAL", "HEAT",
                 "ACID")

#: The subtypes of STRESS, which PD reports in one undifferentiated column.
STRESS_SUBTYPES = ("BIOCIDE", "METAL", "HEAT", "ACID")

#: Compared by default: acquired resistance, and the biocide genes that
#: travel with it on the same elements.
DEFAULT_ELEMENT_TYPES = ("AMR", "BIOCIDE")
