#!/usr/bin/env python3

import os, glob, re, sys
import urllib.request
import datetime as dt
from optparse import OptionParser
import dateutil.parser as dup


def parserSetup():
    # Define a command-line option parser and add the options we need
    parser = OptionParser(  usage="%prog [options]",\
                            version="%prog Version 1.0 (August 6, 2015)"  )

    parser.add_option("-d", "--Date",      dest="Date",
                            help="Last valid date in ISO format",
                            metavar="YYYY-MM-DD")

    parser.add_option("-a", "--Auto", action="store_true", dest="Auto",
                            help="Automatically determine last valid date")

    parser.add_option("-n", "--dry-run", action="store_true", dest="DryRun", default=False,
                            help="List the files that would be deleted, delete nothing")

    parser.add_option("--max-days", type="int", dest="MaxDays", default=60, metavar="N",
                            help="Refuse to delete more than N days (default %default)")

    parser.add_option("--force", action="store_true", dest="Force", default=False,
                            help="Delete also more than --max-days")

    return parser


def removeFilesAfterDate(indate, max_days=60, force=False, dry_run=False):
    '''Delete the files after indate, or none if they are of more than max_days days'''
    #find directories of input year to end of current year
    start_year = indate.year
    this_year = dt.datetime.now().year
    if this_year<start_year: raise Exception
    check_years = [start_year+n for n in range(1+this_year-start_year)]
    remove, days = [], set()
    for year in check_years:
        filelist = sorted(glob.glob('{0}/QinDenton_*.txt'.format(year)) +
                          glob.glob('{0}/QinDenton_*.restart'.format(year)))
        for fn in filelist:
            fdate = dup.parse(re.search(r'\d{8}', fn).group())
            if fdate > indate:
                remove.append(fn)
                days.add(fdate)
    if dry_run:
        for fn in remove: print(fn)
        print('{0} files of {1} days after {2:%Y-%m-%d}, nothing deleted'.format(len(remove), len(days), indate))
        return
    if len(days)>max_days and not force:
        sys.exit('ERROR: {0} days have files after {1:%Y-%m-%d}, more than --max-days {2}. Nothing was deleted. '
                 'Check the date, and use --force if it is right'.format(len(days), indate, max_days))
    for fn in remove:
        os.unlink(fn)


def findLastValidDate():
    '''Parse the OMNI webpage to find the last valid date for IMF and plasma data'''
    # a proxy, if needed, is taken from the environment variable https_proxy
    siteurl = 'https://omniweb.gsfc.nasa.gov/html/omni_min_data.html'
    with urllib.request.urlopen(siteurl, timeout=60) as out:
        dat = out.readlines()
    candidates = [line.decode('latin1') for line in dat if 'IMF and Plasma' in line.decode('latin1')]
    if len(candidates)>=1:
        try:
            first, vdate = [dt.datetime.strptime(d, '%Y-%m-%d')
                            for d in re.findall(r'\d{4}-\d{2}-\d{2}', candidates[0])[:2]]
            if first>=vdate: raise ValueError
        except ValueError:
            raise Exception("Can't uniquely determine a valid end date.  (try)")            
    else:
        raise Exception("Can't uniquely determine a valid end date.")
    return vdate


if __name__=='__main__':
    parser = parserSetup()
    # Parse the args that were (potentially) given to us on the command line
    (options, in_args) = parser.parse_args()
    
    #without a date, print help
    if not (options.Auto or options.Date):
        parser.print_help()
        exit()

    if not options.Auto:
        indate = dup.parse(options.Date)
    else:
        indate = findLastValidDate()
    removeFilesAfterDate(indate, options.MaxDays, options.Force, options.DryRun)
