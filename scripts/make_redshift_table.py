"""Write the table of target redshifts that the harmonic fringe fit uses to mask each AGN's emission lines
(settings.FRINGE_EMISSION_REDSHIFTS, from the environment variable BANZAI_FLOYDS_REDSHIFTS).

Reads the AVA database (table `agn`: name, ra_deg, dec_deg, redshift) and writes a csv with the columns
name, ra_deg, dec_deg, redshift for every target with a redshift and a position.

usage: python scripts/make_redshift_table.py <ava.db> <out.csv>
"""
import csv
import sqlite3
import sys


def main(database, out):
    rows = sqlite3.connect(database).execute(
        'select name, ra_deg, dec_deg, redshift from agn '
        'where redshift is not null and ra_deg is not null and dec_deg is not null order by name').fetchall()
    with open(out, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['name', 'ra_deg', 'dec_deg', 'redshift'])
        writer.writerows(rows)
    print(len(rows), 'targets written to', out)


if __name__ == '__main__':
    main(*sys.argv[1:3])
