# Raw OMNI data go to $(DATA_DIR_RAW)/omni, daily files to $(DATA_DIR_PROCESSED)/qindenton
OMNI = $(DATA_DIR_RAW)/omni
OUT  = $(DATA_DIR_PROCESSED)/qindenton
URL  = https://spdf.gsfc.nasa.gov/pub/data/omni
WGET = wget -nv -N --tries=5 --timeout=60
YEAR = $(shell date +%Y)

# The steps of a full build depend on each other only through the data directories, so
# they are run one after the other, also with make -j: a step starts only when the one
# before it succeeded. Each step can still be run by itself.
all:
	$(MAKE) omniupdate
	$(MAKE) build
	$(MAKE) dataset
	$(MAKE) trim

# keeps the order for steps given on one command line, e.g. make -j4 dataset trim
.NOTPARALLEL:

build: runQD

runQD: Code.f
	gfortran -std=legacy -Werror=line-truncation -O2 -fcheck=bounds -o runQD Code.f

# -N: only files that changed on the server are downloaded again
# The current year has no files on the server at first: a server error (wget exit
# code 8) is accepted for a file that was never downloaded.
omniupdate:
	mkdir -p $(OMNI)/low_res_omni $(OMNI)/high_res_omni
	cd $(OMNI)/low_res_omni && $(WGET) $(URL)/low_res_omni/omni2_all_years.dat $(URL)/low_res_omni/omni2.text
	cd $(OMNI)/high_res_omni && $(WGET) $(URL)/high_res_omni/hroformat.txt
	cd $(OMNI)/high_res_omni && for y in `seq 1981 $$(($(YEAR) - 1))`; do \
	  echo $(URL)/high_res_omni/omni_5min$$y.asc $(URL)/high_res_omni/omni_min$$y.asc; \
	done | xargs -P 4 -n 1 $(WGET)
	cd $(OMNI)/high_res_omni && for f in omni_5min$(YEAR).asc omni_min$(YEAR).asc; do \
	  $(WGET) $(URL)/high_res_omni/$$f || { rc=$$?; \
	    if [ $$rc = 8 ] && [ ! -f $$f ]; then echo "$$f: not on the server yet, skipped"; else exit $$rc; fi; }; \
	done

# hourly first: 1995 at 5 min and 1 min starts from the hourly 1994-12-31 file
dataset: runQD
	./build_dataset.sh 60 1963 `expr $(YEAR) - 1962`
	./build_dataset.sh 5 1995 `expr $(YEAR) - 1994`
	./build_dataset.sh 1 1995 `expr $(YEAR) - 1994`

# regression tests; needs the OMNI files, writes only to a temporary directory
test:
	python3 tests/test_qd.py

# remove days after the end of the OMNI IMF and plasma data
trim:
	cd $(OUT) && python $(CURDIR)/removeQDAfterDate.py -a

.PHONY: all build omniupdate dataset trim test
