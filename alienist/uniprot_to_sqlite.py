#!/usr/bin/env python3

import os
import sys
import argparse
import sqlite3
import json
import zlib
from Bio import SwissProt

from alienist import global_functions


software_description = '''
                        Converter: UniProt metadata file to SQLite database
                        '''


""" uniprotdb ENTRIES (entries on rows)
Line code	Content	Occurrence in an entry
ID	Identification	Once; starts the entry
AC	Accession number(s)	Once or more
DT	Date	Three times
DE	Description	Once or more
GN	Gene name(s)	Optional
OS	Organism species	Once or more
OG	Organelle	Optional
OC	Organism classification	Once or more
OX	Taxonomy cross-reference	Once
OH	Organism host	Optional
RN	Reference number	Once or more
RP	Reference position	Once or more
RC	Reference comment(s)	Optional
RX	Reference cross-reference(s)	Optional
RG	Reference group	Once or more (Optional if RA line)
RA	Reference authors	Once or more (Optional if RG line)
RT	Reference title	Optional
RL	Reference location	Once or more
CC	Comments or notes	Optional
DR	Database cross-references	Optional
PE	Protein existence	Once
KW	Keywords	Optional
FT	Feature table data	Once or more in Swiss-Prot, optional in TrEMBL
SQ	Sequence header	Once
(blanks)	Sequence data	Once or more
//	Termination line	Once; ends the entry
"""




def main(argv=None):
    ### Parse input arguments
    ## setup
    parser = argparse.ArgumentParser(description=software_description)

    parser.add_argument('-i','--input',required=True,help='Path to UniProt data file (.dat or .dat.gz)')
    parser.add_argument('-o','--output',required=True,help='Path to output database file')

    parser.add_argument('--keys_to_parse',required=False,default=None,type=str,help='Specify which keys to parse from uniprot database. Separate multiple entries by comma. Spaces forbidden. Case insensitive. (default: parse all keys)')

    parser.add_argument('--keys_to_ignore',required=False,default='sequence',type=str,help='Specify which keys to ignore from uniprot database. Separate multiple entries by comma. Spaces forbidden. Case insensitive. (default: ignore "sequence")')

    ## parse input
    args = parser.parse_args(argv)

    uniprot_db_file = args.input
    output_sqlite_file = args.output
    keys_to_parse_user = args.keys_to_parse
    keys_to_ignore_user = args.keys_to_ignore
    ## format
    # keys_to_parse
    if keys_to_parse_user:
        tmp_keys_to_parse_user = set()
        for key in keys_to_parse_user.split(','):
            tmp_keys_to_parse_user.add(key.lower())
        keys_to_parse_user = tmp_keys_to_parse_user
        print(f'Database keys to parse have been specified, will try to parse the following keys (case insensitive): {keys_to_parse_user}')
    # keys_to_ignore
    if keys_to_ignore_user:
        tmp_keys_to_ignore_user = set()
        for key in keys_to_ignore_user.split(','):
            tmp_keys_to_ignore_user.add(key.lower())
        keys_to_ignore_user = tmp_keys_to_ignore_user
        print(f'Database keys to skip have been specified, will not parse the following keys (case insensitive): {keys_to_ignore_user}')

    ## Warn user if database file already existed
    if os.path.exists(output_sqlite_file):
        print(f'WARNING: Database file {output_sqlite_file} already exists! Please remove it before continuing')
        print('Terminating!')
        return 1

    ### Convert uniprot metadata file to SQLite database
    print('Reading Uniprot DB-file to determine keys and value formats...')

    # open file handle
    uniprotdb_fo_raw = global_functions.open_maybe_gzip(uniprot_db_file)
    ## parse keys and value formats in uniprot db (required to set up sqlite database table)
    uniprotdb_fo = SwissProt.parse(uniprotdb_fo_raw)
    metadata_keys_count = {}
    metadata_keys_type = {}
    uniproddb_num_lines = 0
    ln = -1  # stays -1 when the file yields no entries at all
    try:
        for ln,entry in enumerate(uniprotdb_fo):
            # INFO-printer
            if ln%100000 == 0: print(f'Processed {ln} lines')
            uniproddb_num_lines += 1
            # Check keys and value types
            for key,value in entry.__dict__.items():
                # check if user supplied keys_to_parse, then skip this key if not part of that set
                if keys_to_parse_user != None and not key.lower() in keys_to_parse_user: continue
                # check if user supplied keys_to_ignore, then skip this key if part of that set
                if keys_to_ignore_user != None and key.lower() in keys_to_ignore_user: continue

                if not key in metadata_keys_count:            metadata_keys_count[key] = 0
                metadata_keys_count[key] += 1

                if not key in metadata_keys_type:             metadata_keys_type[key] = set()
                metadata_keys_type[key].add(type(value))
    except (EOFError, zlib.error) as exc:
        uniprotdb_fo_raw.close()
        print(f'ERROR: {uniprot_db_file} is a truncated or corrupt gzip file ({exc}); '
              'the download or copy is probably incomplete.')
        return 1
    except (SwissProt.SwissProtParserError, UnicodeDecodeError) as exc:
        uniprotdb_fo_raw.close()
        print(f'ERROR: {uniprot_db_file} could not be read as a UniProt .dat file ({exc}).')
        return 1
    # INFO-printer
    print(f'Processed {ln + 1} entries, now done!')
    # close file handle
    uniprotdb_fo_raw.close()

    ## Refuse an input that yielded no entries (wrong format or truncated download)
    if uniproddb_num_lines == 0:
        print(f'ERROR: no UniProt entries could be parsed from {uniprot_db_file}. '
              'Check that the input is a UniProt .dat/.dat.gz metadata file and that the download is complete.')
        return 1

    ## Make mapping dicts for SQLite
    # Define value type in sqlite database
    value_type_map = {}
    value_type_map[str] = 'TEXT'
    value_type_map[int] = 'INTEGER'
    value_type_map[dict] = 'TEXT' # make to json object
    value_type_map[list] = 'TEXT' # make to json object
    value_type_map[tuple] = 'TEXT' # make to json object

    value_types_to_jsonify = (dict,list,tuple)
    # Define forbidden keys by SQLite syntax (e.g. "references" is reserved syntax)
    forbidden_sql_keys = {}
    forbidden_sql_keys['references'] = '_references'

    ## Add custom keys (custom key-specified handler below in parser)
    stringdb_key = 'stringdb'
    if (keys_to_parse_user == None) or (stringdb_key in keys_to_parse_user):
        metadata_keys_type[stringdb_key] = {str}

    ## init database
    # init db
    print('Init db')
    os.makedirs(os.path.dirname(os.path.abspath(output_sqlite_file)), exist_ok=True)
    # build into a temporary file and rename it into place at the end, so an
    # interrupted build cannot leave a partial .sql that parse would accept
    final_sqlite_file = output_sqlite_file
    output_sqlite_file = final_sqlite_file + '.tmp'
    if os.path.exists(output_sqlite_file):
        os.remove(output_sqlite_file)       # left by an earlier interrupted build
    conn = sqlite3.connect(output_sqlite_file)
    cursor = conn.cursor()
    # compile table column keys and types
    sqlite_table_key_types_arr = []
    for key,value_types in metadata_keys_type.items():
        # one column per key: a key observed with several value types (e.g. str in
        # one entry, list in another) must not emit a duplicate column, which would
        # make CREATE TABLE fail. With mixed types, store as TEXT (json-ified).
        mapped_types = {value_type_map[t] for t in value_types if t in value_type_map}
        for value_type in value_types:
            if value_type not in value_type_map:
                print(f'Value type {value_type} for key {key} did not have a counterpart in value_type_map. Please add this entry if you think it should be in the database')
                print('Skipping and moving on...')
        if not mapped_types:
            continue
        # check if this key is forbidden in SQL and if so then remap it
        if key in forbidden_sql_keys:
            key = forbidden_sql_keys[key]
        column_type = mapped_types.pop() if len(mapped_types) == 1 else 'TEXT'
        sqlite_table_key_types_arr.append([key,column_type])
    sqlite_table_key_types_str = ', '.join([' '.join(x) for x in sqlite_table_key_types_arr]) # formatted as "key1 value_type1, key2 value_type2, ..."
    sqlite_table_keys = [x[0] for x in sqlite_table_key_types_arr] # arr of column keys
    # write table columns and value types
    print('Init table "uniprot"')
    cursor.execute(f'''
                   CREATE TABLE uniprot ({sqlite_table_key_types_str})
                   ''')

    conn.commit()

    ## parse uniprot metadata file and add it to the sqlite database as rows
    # open file handle
    uniprotdb_fo_raw = global_functions.open_maybe_gzip(uniprot_db_file)

    # function to make json dumps skip objects that cannot be dumped
    def json_dumps_try_function(obj):
        try:
            json.dumps(obj)
            return obj
        except (TypeError, ValueError):
            return f'<Non-serializable: {type(obj).__name__}>'

    print('Writing rows, this might take a while...')
    uniprotdb_fo = SwissProt.parse(uniprotdb_fo_raw)
    num_accumulated_to_commit = 10000 # commit once every X rows have been inserted
    num_accumulated = 0
    for ln,entry in enumerate(uniprotdb_fo):
        ## INFO-printer
        if ln%100000 == 0: print(f'Processed {ln} lines ({ int( (ln/uniproddb_num_lines) * 1000)/10} %)') # Another way of rounding to 1 digit percent, "round" bugs out with some decimal fractions that cannot be represented excatly as a float

        ## Compute SwissProt object to python dict with key->value, where values are json-ified for e.g. dict/list/tuple
        tmp_data = {}
        for key,value in entry.__dict__.items():
            # check if key was forbidden, then get substitute
            if key in forbidden_sql_keys:
                key = forbidden_sql_keys[key]
            # check if need to json-dump
            value_type = type(value)
            if value_type in value_types_to_jsonify:
                # try to make json-dump. If it fails, then try to parse the object (manually determined for e.g. "References")
                try:
                    value = json.dumps(value)
                except (TypeError, ValueError):
                    try:
                        value = json.dumps([(x.__dict__) for x in value],default=json_dumps_try_function) # when testing, this only occur for "features" key. Nested object "SimpleLocation" failed next. Added a function to handle (skip) that error and move on.
                    except (TypeError, ValueError, AttributeError):
                        print('Undetermined object which was not compatible with "json dumps". Please implement parser for it. Key and Value:')
                        print(f'{key}')
                        print(f'{value}')
                        print('Skipping it and moving on to the next...')
                        continue
            # save
            tmp_data[key] = value

        ## Correct some values, e.g. "taxonomy_id" is a list but it always has one entry
        # "taxonomy_id" (seems to always be x1 entry in list)
        taxonomy_id_key = 'taxonomy_id'
        if taxonomy_id_key in tmp_data:
            taxonomy_id_arr = json.loads(tmp_data[taxonomy_id_key])
            if len(taxonomy_id_arr) != 1:
                print(f'Found unexpected list with multiple entries of taxonomy ids, this has usually been a list of a single entry: {taxonomy_id_arr}')
                print('Need to implement support')

            tmp_data[taxonomy_id_key] = taxonomy_id_arr[0]
        # Note: "accessions" is not always a single entry, e.g. "['Q60885', 'Q8VGC0'] and ['Q60888', 'B9EJ08', 'Q7TRA8', 'Q8VEP7']"

        ## Add data for custom keys
        # define custom keys
        custom_add_keys = []
        custom_add_keys.append(stringdb_key)
        # init-add custom key to write-dict
        for custom_key in custom_add_keys:
            tmp_data[custom_key] = None
        # update custom keys with values from data, if it exists
        if 'cross_references' in tmp_data: # get "STRING" entry if it exists
            for chunk in json.loads(tmp_data['cross_references']):
                if chunk[0] == 'STRING':
                    tmp_data[stringdb_key] = chunk[1]

                    ## sanity check that chunk[2] is always empty ('-')
                    if not chunk[2] == '-':
                        print(f'Found an unexpected symbol in field 2 of STRING entry: {chunk}')
                        print('Need to implement support')

        ## Compile base sql save
        sql_values_arr = []
        for key in sqlite_table_keys:
            sql_values_arr.append(tmp_data[key])

        sql_values_str2 = ','.join(['?']*len(sql_values_arr))

        ## Write row
        # execute
        cursor.execute(f'''
                       INSERT INTO uniprot
                       ({', '.join(sqlite_table_keys)})
                       VALUES
                       ({sql_values_str2})
                       ''',
                       sql_values_arr)
        # check if commit
        num_accumulated += 1
        if num_accumulated > num_accumulated_to_commit:
            num_accumulated = 0
            conn.commit()
    # INFO-printer
    print(f'Processed {ln} lines (100 %), now done')
    # do final commit
    if num_accumulated > 0:
        conn.commit()
    # index the lookup key AFTER the bulk load (cheaper than maintaining it per
    # row): parse joins its subject IDs against entry_name, and without an index
    # that join scanned the whole table -- the full TrEMBL table, per run
    if 'entry_name' in sqlite_table_keys:
        print('Indexing entry_name')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_uniprot_entry_name ON uniprot (entry_name)')
        conn.commit()
    # close file handle
    uniprotdb_fo_raw.close()
    # close sqlite database handle
    conn.close()
    os.replace(output_sqlite_file, final_sqlite_file)

    print('... done!')
    return 0


if __name__ == '__main__':
    sys.exit(main())
