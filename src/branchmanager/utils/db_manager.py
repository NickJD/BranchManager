# src/branchmanager/utils/db_manager.py

"""
Utility module for handling all common SQLite database interactions across 
the BranchManager suite (e.g., Mailroom, Taxonomy, Dashboard).

Purpose: To centralize database connection setup, transaction management, 
and basic CRUD operations, thereby eliminating redundant code blocks from 
individual command modules.

Note: All methods should be wrapped in proper error handling (try/except) 
to prevent cascading failures.
"""

import sqlite3
from typing import List, Tuple, Optional

DATABASE_TIMEOUT = 60 # seconds

def get_db_connection(db_path: str) -> sqlite3.Connection:
    """
    Establishes a connection to the SQLite database.
    
    Args:
        db_path: Absolute or relative path to the SQLite file.
        
    Returns:
        A connected sqlite3.Connection object.
    """
    try:
        conn = sqlite3.connect(db_path)
        # Set row factory for easy dictionary access
        conn.row_factory = sqlite3.Row
        return conn
    except sqlite3.Error as e:
        raise ConnectionError(f"Failed to connect to database at {db_path}: {e}")

def execute_query(conn: sqlite3.Connection, query: str, params: Optional[Tuple] = (), fetch_one: bool = False) -> Optional[List[sqlite3.Row]]:
    """
    Executes a single SQL query and handles cursor management.
    
    Args:
        conn: The active database connection.
        query: The SQL query string (e.g., "SELECT * FROM table WHERE id=?").
        params: A tuple of parameters to safely inject into the query.
        fetch_one: If True, returns only one result row; otherwise, returns a list.
        
    Returns:
        A list of results if multiple are expected, or None on failure.
    """
    cursor = conn.cursor()
    try:
        cursor.execute(query, params)
        if query.strip().upper().startswith("SELECT"):
            results = cursor.fetchall()
            return [r for r in results] if not fetch_one else list(results)[0]
        else:
            # For INSERT/UPDATE/DELETE queries, just execute and commit
            conn.commit()
            return None 
    except sqlite3.Error as e:
        logging.error(f"Database error during query execution: {e}")
        raise RuntimeError(f"SQL Execution Failed: {e}")

def initialize_table(conn: sqlite3.Connection, table_name: str, schema: str) -> None:
    """
    Creates a table if it does not exist.
    """
    try:
        cursor = conn.cursor()
        # Using IF NOT EXISTS prevents errors on rerun
        create_table_query = f"CREATE TABLE IF NOT EXISTS {table_name} ({schema});"
        cursor.execute(create_table_query)
        conn.commit()
    except sqlite3.Error as e:
        raise RuntimeError(f"Failed to initialize table {table_name}: {e}")

# Example usage reminder for modules:
# 1. conn = get_db_connection('path/to/db.sqlite')
# 2. execute_query(conn, "INSERT INTO results (col) VALUES (?)", ("data",))
# 3. results = execute_query(conn, "SELECT * FROM results WHERE col LIKE ?", ("%new%",), fetch_one=False)
# 4. conn.close()