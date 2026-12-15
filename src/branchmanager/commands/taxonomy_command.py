# src/branchmanager/commands/taxonomy_command.py

"""
Module dedicated to handling all taxonomy-related workflows. 
This encapsulates logic for reference-based classification, GTDB integration, 
and taxonomic conflict resolution. It is responsible for maintaining the 
authoritative lineage of isolated genomes.

Usage:
    from branchmanager.commands.taxonomy_command import TaxonomyCommand
    # Example usage: taxonomy = TaxonomyCommand(config)
    # success = taxonomy.run_classification(...)
"""

from typing import Dict, Any, List
# Import the centralized utility layer for DB operations
from ..utils.db_manager import get_db_connection, execute_query

class TaxonomyCommand:
    """
    Core class for running the Taxonomy stage analysis. Manages classification 
    and pangenome assessment against reference databases (e.g., GTDB).
    """
    def __init__(self, config: Dict[str, Any]):
        """Initializes the command with project-specific configuration."""
        self.config = config
        print(f"TaxonomyCommand initialized for project {config.get('project_id', 'UNKNOWN')}")

    def run_classification(self, sample_reads: str, reference_db: str) -> bool:
        """
        Performs the primary classification of marker sequences using 
        external databases (e.g., BLAST/VSEARCH).
        
        Args:
            sample_reads: Path to reads needing classification.
            reference_db: The database file used for comparison.
            
        Returns:
            True if classification was successful and results were logged.
        """
        print(f"Running Classification on {sample_reads} against DB: {reference_db}")
        # Placeholder logic: Call external bioinformatics tools (VSEARCH, etc.)
        if not sample_reads or not reference_db:
             raise ValueError("Both sample_reads and reference_db must be provided for classification.")
        
        # --- IMPROVEMENT: Use centralized DB utility for logging results ---
        try:
            conn = get_db_connection(self.config['database_path'])
            execute_query(conn, "INSERT INTO taxonomy_evidence (read_id, match_score) VALUES (?, ?)", 
                          ("sample123", 0.95), fetch_one=False)
            print("Taxonomy evidence successfully logged to the central database.")
        except ConnectionError as e:
             print(f"WARNING: Could not log taxonomy evidence due to DB error: {e}")
        finally:
            # Ensure connection is closed even if errors occur
            conn.close() 
            
        return True

    def run_pangenome_assessment(self, isolate_ids: List[str], gtdb_ref: str) -> bool:
        """
        Assesses pangenomic coverage and grouping against a GTDB-derived reference set.
        
        Args:
            isolate_ids: A list of unique sample identifiers.
            gtdb_ref: Path to the full GTDB representative FASTA file.
            
        Returns:
            True if assessment was successful.
        """
        print(f"Running Pangenome Assessment for {len(isolate_ids)} isolates.")
        # Placeholder logic: Logic involving domain mapping and coverage calculation
        return True

    @staticmethod
    def run_standalone(project_config: Dict[str, Any], **kwargs) -> None:
        """
        Utility function to allow running the core workflow without full CLI overhead.
        This method acts as a simplified entry point for internal calls.
        """
        print("--- Starting Standalone Taxonomy Workflow ---")
        command = TaxonomyCommand(project_config)
        try:
            success = command.run_classification(
                sample_reads=kwargs.get('reads'), 
                reference_db=kwargs.get('ref')
            )
            if success:
                 command.run_pangenome_assessment(
                     isolate_ids=kwargs.get('isolates', []), 
                     gtdb_ref=kwargs.get('gtdb_ref')
                )
        # --- IMPROVEMENT: Catch specific known exceptions (ValueError, ConnectionError) ---
        except ValueError as e:
             print(f"Workflow failed due to missing input parameters: {e}")
        except Exception as e:
             # General catch-all remains for unexpected system failures, but is minimal.
             print(f"CRITICAL ERROR in standalone workflow: {type(e).__name__} - {str(e)}")