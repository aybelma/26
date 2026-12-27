# make            : compile les deux programmes
# make debug      : compile avec tous les controles (lent)
# make test       : petits calculs de validation (quelques minutes)
# make clean      : efface les fichiers de compilation

FC      ?= gfortran
ifeq ($(origin FC),default)
FC      := gfortran
endif
FFLAGS  ?= -O3 -march=native -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals
OBJDIR  := build

MODULES := mc_outils mc_reseau mc_modeles mc_simulation mc_analyse mc_entree mc_sorties \
           mc_hysteresis mc_diagramme mc_pilote
OBJ     := $(MODULES:%=$(OBJDIR)/%.o)

all: spinelle perovskite

spinelle perovskite: %: src/%.f90 $(OBJ)
	$(FC) $(FFLAGS) -I$(OBJDIR) -J$(OBJDIR) -o $@ $< $(OBJ)

$(OBJDIR)/%.o: src/%.f90 | $(OBJDIR)
	$(FC) $(FFLAGS) -J$(OBJDIR) -c -o $@ $<

$(OBJDIR):
	mkdir -p $@

$(OBJDIR)/mc_reseau.o:     $(OBJDIR)/mc_outils.o
$(OBJDIR)/mc_modeles.o:    $(OBJDIR)/mc_reseau.o
$(OBJDIR)/mc_simulation.o: $(OBJDIR)/mc_modeles.o
$(OBJDIR)/mc_analyse.o:    $(OBJDIR)/mc_simulation.o
$(OBJDIR)/mc_entree.o:     $(OBJDIR)/mc_outils.o
$(OBJDIR)/mc_sorties.o:    $(OBJDIR)/mc_analyse.o $(OBJDIR)/mc_simulation.o
$(OBJDIR)/mc_hysteresis.o: $(OBJDIR)/mc_sorties.o
$(OBJDIR)/mc_diagramme.o:  $(OBJDIR)/mc_sorties.o $(OBJDIR)/mc_entree.o
$(OBJDIR)/mc_pilote.o:     $(OBJDIR)/mc_hysteresis.o $(OBJDIR)/mc_diagramme.o $(OBJDIR)/mc_entree.o

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="-O1 -g -fopenmp -std=f2018 -Wall -Wextra -Wno-compare-reals -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow"

test: all
	sh tests/verifier.sh

clean:
	rm -rf $(OBJDIR) spinelle perovskite

.PHONY: all debug test clean
