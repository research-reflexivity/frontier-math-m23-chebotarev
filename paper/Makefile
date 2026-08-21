LATEXMK ?= latexmk
PDFINFO ?= pdfinfo
NAME := main
OUTPUT := LeLay_M23_Chebotarev_Covariance_Defect_Draft_2026-08-21.pdf

.PHONY: all verify qa clean

all:
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error $(NAME).tex
	cp $(NAME).pdf $(OUTPUT)

verify:
	cd .. && python3 scripts/verify_chebotarev_constants.py --constants-only
	cd .. && python3 scripts/verify_covariance_defect_theorem.py

qa: all
	$(PDFINFO) $(OUTPUT)
	! grep -E "Overfull|Undefined control sequence|LaTeX Error|undefined references" $(NAME).log

clean:
	$(LATEXMK) -C $(NAME).tex
