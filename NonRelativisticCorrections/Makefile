#-*- Makefile -*-
## Choose compiler: gfortran,ifort
COMPILER=gfortran
## Choose PDF: native,lhapdf
## LHAPDF package has to be installed separately
PDF=lhapdf
ANALYSIS=spincorr
#
ifeq ("$(COMPILER)","gfortran")
F77= gfortran -ffixed-line-length-none -fno-automatic 	-std=legacy
## -fbounds-check sometimes causes a weird error due to non-lazy evaluation
## of boolean in gfortran.
#FFLAGS= -Wall -Wimplicit-interface -fbounds-check
## For floating point exception trapping  uncomment the following 
#FPE=-ffpe-trap=invalid,zero,overflow
## gfortran 4.4.1 optimized with -O3 yields erroneous results
## Use -O2 to be on the safe side
# OPT=-O3
## For debugging uncomment the following
# OPT=-O0
# DEBUG= -ggdb
#DEBUG= -ggdb -pg
endif

ifeq ("$(COMPILER)","ifort")
F77 = ifort -save  -extend_source
CXX = icpc
LIBS = -limf
FFLAGS =  -check
## For floating point exception trapping  uncomment the following 
FPE = -fpe0
#OPT = -O3 #-fast
## For debugging uncomment the following
#DEBUG= -debug -g
endif

OBJ=obj-$(COMPILER)

POWHEGBOX=$(shell realpath ../../)
HVQ=$(POWHEGBOX)/hvq

PWD=$(shell pwd)

VPATH=./:$(HVQ)/:$(POWHEGBOX)/:$(OBJ)/

INCLUDE0=$(HVQ)
INCLUDE2=$(POWHEGBOX)/include
FF=$(F77) $(FFLAGS) $(FPE) $(OPT) $(DEBUG) -I. -I$(INCLUDE0) -I$(INCLUDE2)


#INCLUDE =$(wildcard ../include/*.h *.h include/*.h)

ifeq ("$(PDF)","lhapdf")
LHAPDF_CONFIG=lhapdf-config
PDFPACK=lhapdf6if.o lhapdf6ifcc.o
FJCXXFLAGS+= $(shell $(LHAPDF_CONFIG) --cxxflags)
LIBSLHAPDF= -Wl,-rpath,$(shell $(LHAPDF_CONFIG) --libdir)  -L$(shell $(LHAPDF_CONFIG) --libdir) -lLHAPDF -lstdc++
ifeq  ("$(STATIC)","-static") 
## If LHAPDF has been compiled with gfortran and you want to link it statically, you have to include
## libgfortran as well. The same holds for libstdc++. 
## One possible solution is to use fastjet, since $(shell $(FASTJET_CONFIG) --libs --plugins ) -lstdc++
## does perform this inclusion. The path has to be set by the user. 
 LIBGFORTRANPATH=/usr/lib/gcc/x86_64-redhat-linux/4.1.2
 LIBSTDCPP=/lib64
 LIBSLHAPDF+=  -L$(LIBGFORTRANPATH)  -lgfortranbegin -lgfortran -L$(LIBSTDCPP) -lstdc++
endif
LIBS+=$(LIBSLHAPDF)
else
PDFPACK=mlmpdfif.o hvqpdfpho.o
endif

## if you modify the analysis using fastjet uncoment the following
# ifeq ("$(ANALYSIS)","spincorr")
# PWHGANAL=pwhg_analysis-top-spincorr.o
# FASTJET_CONFIG=$(shell which fastjet-config)
# LIBSFASTJET += $(shell $(FASTJET_CONFIG) --libs --plugins ) -lstdc++
# FJCXXFLAGS+= $(shell $(FASTJET_CONFIG) --cxxflags)
# PWHGANAL+= fastjetsisconewrap.o fastjetktwrap.o fastjetfortran.o
# PWHGANAL+=pwhg_bookhist-multi-new.o  boostrot4.o multi_plot.o
# endif

ifeq ("$(ANALYSIS)","spincorr")
PWHGANAL=pwhg_analysis-top-spincorr.o getRecTop.o
FASTJET_CONFIG=$(shell which fastjet-config)
LIBSFASTJET += $(shell $(FASTJET_CONFIG) --libs --plugins ) -lstdc++
FJCXXFLAGS+= $(shell $(FASTJET_CONFIG) --cxxflags)
PWHGANAL+= fastjetsisconewrap.o fastjetktwrap.o fastjetfortran.o
PWHGANAL+= pwhg_bookhist-multi-new.o  boostrot4.o multi_plot.o
endif

# PYTHIA 8
PYTHIA_CONFIG=$(shell which pythia8-config)

FJCXXFLAGS+=-I$(shell $(PYTHIA_CONFIG) --includedir)
FJCXXFLAGS+=-I$(shell $(PYTHIA_CONFIG) --includedir)/Pythia8
FJCXXFLAGS+=-I$(shell $(PYTHIA_CONFIG) --includedir)/Pythia8Plugins

LIBPYTHIA8= -L$(shell $(PYTHIA_CONFIG) --libdir) -lpythia8 -ldl $(stdclib)


%.o: %.f $(INCLUDE)
	$(FF) -c -o $(OBJ)/$@ $<

%.o: %.c
	$(CC) $(DEBUG) -c -o $(OBJ)/$@ $^ 

%.o: %.cc
	$(CXX) $(DEBUG) -c -o $(OBJ)/$@ $^ $(FJCXXFLAGS)
LIBS+=-lz
USER=init_couplings.o init_processes.o virtual1.o	\
     real.o  Born.o Born_phsp.o ttdec-revise.o $(PWHGANAL)

USER2=init_couplings.o init_processes.o virtual2.o	                \
      real2.o  Born2.o Born_phsp-thr2.o threshCorrs.o ttdec-revise-thr2.o              \
      twvirts2.o phasespaceonshell.o $(PWHGANAL)

PWHG0=pwhg_main.o pwhg_init.o bbinit.o btilde.o lhefwrite.o		\
	LesHouches.o LesHouchesreg.o gen_Born_phsp.o find_regions.o	\
	test_Sudakov.o pt2maxreg.o sigborn.o gen_real_phsp.o maxrat.o	\
	gen_index.o gen_radiation.o Bornzerodamp.o sigremnants.o	\
	random.o boostrot.o bra_ket_subroutines.o cernroutines.o	\
	init_phys.o powheginput.o pdfcalls.o sigreal.o sigcollremn.o	\
	pwhg_analysis_driver.o checkmomzero.o		\
	setstrongcoupl.o integrator.o newunit.o mwarn.o sigsoftvirt.o	\
	sigvirtual.o reshufflemoms.o  setlocalscales.o    \
        validflav.o mint_upb.o  pwhgreweight.o opencount.o              \
        ubprojections.o $(PDFPACK) $(FPEOBJ) lhefread.o                 \
        pwhg_io_interface.o rwl_weightlists.o rwl_setup_param_weights.o \
	coulombAlpha.o

PWHG=$(PWHG0) sigcollsoft.o  $(USER)

PWHG2=$(PWHG0) sigcollsoft2.o  $(USER2)


pwhg_main-thr2:$(PWHG2) 
	$(FF) $(patsubst %,$(OBJ)/%,$(PWHG2)) $(LIBS) $(LIBSFASTJET) $(STATIC) -o $@

pwhg_main-thr1:$(PWHG)
	$(FF) $(patsubst %,$(OBJ)/%,$(PWHG)) $(LIBS) $(LIBSFASTJET) $(STATIC) -o $@

LHEF=lhef_analysis.o boostrot.o random.o cernroutines.o		\
     opencount.o powheginput.o $(PWHGANAL)	\
     lhefread.o pwhg_io_interface.o rwl_weightlists.o newunit.o pwhg_analysis_driver.o $(FPEOBJ)

# target to analyze LHEF output
lhef_analysis:$(LHEF)
	$(FF) $(patsubst %,$(OBJ)/%,$(LHEF)) $(LIBS) $(LIBSFASTJET) $(STATIC)  -o $@ 



# target to read event file, shower events with HERWIG + analysis
HERWIG=main-HERWIG.o setup-HERWIG-lhef.o herwig.o powheginput.o\
	pwhg_bookhist.o $(PWHGANAL) lhefread.o pwhg_io_interface.o rwl_weightlists.o opencount.o pdfdummies.o $(FPEOBJ)

main-HERWIG-lhef: $(HERWIG)
	$(FF) $(patsubst %,$(OBJ)/%,$(HERWIG))  $(LIBSFASTJET)  $(STATIC) -o $@

# target to read event file, shower events with PYTHIA + analysis
PYTHIA=main-PYTHIA.o setup-PYTHIA-lhef.o pythia.o boostrot.o powheginput.o \
	pwhg_bookhist.o $(PWHGANAL) lhefread.o pwhg_io_interface.o rwl_weightlists.o newunit.o pdfdummies.o		\
	pwhg_analysis_driver.o random.o cernroutines.o opencount.o	\
	$(FPEOBJ)

main-PYTHIA-lhef: $(PYTHIA)
	$(FF) $(patsubst %,$(OBJ)/%,$(PYTHIA)) $(LIBSFASTJET)  $(STATIC) -o $@

# target to read event file, shower events with PYTHIA8 + analysis
PYTHIA8=main-PYTHIA8.o pythia8F77.o boostrot.o powheginput.o \
	$(PWHGANAL) opencount.o lhefread.o pwhg_io_interface.o newunit.o pdfdummies.o \
	random.o cernroutines.o bra_ket_subroutines.o utils.o \
	$(FPEOBJ) \
	rwl_weightlists.o $(LIBZDUMMY) 

main-PYTHIA8-lhef: $(PYTHIA8)
	@echo "compiling pythia8"
	@echo $(PYTHIA_CONFIG)
	$(FF) $(patsubst %,obj-$(COMPILER)/%,$(PYTHIA8)) $(LIBSFASTJET) $(LIBPYTHIA8) -lz $(LIBS) -o $@-$(COMPILER)

# target to cleanup
.PHONY: clean
clean:
	rm -f $(OBJ)/*.o pwhg_main lhef_analysis main-HERWIG-lhef	\
	main-PYTHIA-lhef



Born2.o : Born2.f nlegborn.h 
Born.o : Born.f keysForReweight.h nlegborn.h 
Born_phsp-thr2.o : Born_phsp-thr2.f virtualities.h nlegborn.h 
Born_phsp-thr.o : Born_phsp-thr.f virtualities.h nlegborn.h 
coulombAlpha.o : coulombAlpha.f keysForReweight.h 
init_couplings.o : init_couplings.f keysForReweight.h nlegborn.h 
init_processes.o : init_processes.f nlegborn.h 
main-PYTHIA8.o : main-PYTHIA8.f nlegborn.h 
real2.o : real2.f nlegborn.h 
rwl_setup_param_weights.o : rwl_setup_param_weights.f keysForReweight.h 
sigcollsoft2.o : sigcollsoft2.f nlegborn.h 
threshCorrs.o : threshCorrs.f keysForReweight.h nlegborn.h 
ttdec-revise-thr2.o : ttdec-revise-thr2.f virtualities.h 
ttdec-revise-thr.o : ttdec-revise-thr.f virtualities.h 
virtual1.o : virtual1.f nlegborn.h 
virtual2.o : virtual2.f nlegborn.h 
