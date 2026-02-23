# Makefile for IVF/SPEA2 Paper

PROJNAME = ivf_spea2_paper
MAIN_FILE = sn-article.tex
SRC_DIR = src
OUTPUT_DIR = build

# Tools
LATEXMK = latexmk
LATEXMK_FLAGS = -pdf -pdflatex="pdflatex -interaction=nonstopmode" -outdir=../$(OUTPUT_DIR) -cd

# Environment variables for LaTeX to findcls/bst/images
CURDIR=$(shell pwd)
export TEXINPUTS=$(CURDIR)/cls:$(CURDIR)/figures:
export BIBINPUTS=$(CURDIR)/bib:$(CURDIR)/bib/bst:
export BSTINPUTS=$(CURDIR)/bib:$(CURDIR)/bib/bst:

.PHONY: all clean view install-deps

all: $(OUTPUT_DIR)/sn-article.pdf

$(OUTPUT_DIR)/sn-article.pdf: $(SRC_DIR)/$(MAIN_FILE)
	@mkdir -p $(OUTPUT_DIR)
	$(LATEXMK) $(LATEXMK_FLAGS) $(SRC_DIR)/$(MAIN_FILE)

clean:
	rm -rf $(OUTPUT_DIR)

view: all
	xdg-open $(OUTPUT_DIR)/sn-article.pdf

install-deps:
	@echo "Please run: sudo apt-get update && sudo apt-get install texlive-full latexmk"
