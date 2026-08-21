PYTHON ?= python3
LATEXMK ?= latexmk
MAGMA ?= magma

.PHONY: verify constants covariance-constants exceptional-places \
	reduction-7-11 reduction-5 reduction-3 reduction-2 reduction-23 \
	elkies-audit hjlppz-audit verify-magma verify-magma-generated \
	verify-magma-record magma-constants magma-exceptional magma-hjlppz-good \
	magma-elkies-good magma-hjlppz-bad magma-finite-audit paper clean-paper

verify: exceptional-places reduction-7-11 reduction-5 reduction-3 reduction-2 \
	reduction-23 elkies-audit hjlppz-audit
	$(PYTHON) scripts/verify_chebotarev_constants.py
	$(PYTHON) scripts/verify_covariance_defect_theorem.py
	$(PYTHON) scripts/emit_chebotarev_magma_suite.py --check
	$(PYTHON) scripts/verify_magma_public_record.py

constants:
	$(PYTHON) scripts/verify_chebotarev_constants.py --constants-only
	$(PYTHON) scripts/verify_covariance_defect_theorem.py

covariance-constants:
	$(PYTHON) scripts/verify_covariance_defect_theorem.py

exceptional-places:
	$(PYTHON) scripts/run_exceptional_place_certificate.py

reduction-7-11:
	$(PYTHON) scripts/run_wild_reduction_analysis.py

reduction-5:
	$(PYTHON) scripts/run_p5_reduction_analysis.py

reduction-3:
	$(PYTHON) scripts/run_p3_reduction_analysis.py

reduction-2:
	$(PYTHON) scripts/run_p2_reduction_analysis.py

reduction-23:
	$(PYTHON) scripts/run_p23_reduction_analysis.py

elkies-audit:
	$(PYTHON) scripts/run_elkies_audit.py

hjlppz-audit:
	$(PYTHON) scripts/run_hjlppz_normalized_recovery.py

verify-magma: verify-magma-generated magma-constants magma-exceptional \
	magma-hjlppz-good magma-elkies-good magma-hjlppz-bad magma-finite-audit

verify-magma-generated:
	$(PYTHON) scripts/emit_chebotarev_magma_suite.py --check

verify-magma-record: verify-magma-generated
	$(PYTHON) scripts/verify_magma_public_record.py

magma-constants: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_chebotarev_constants.m

magma-exceptional: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_exceptional_places.m

magma-hjlppz-good: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_hjlppz_good_reduction.m

magma-elkies-good: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_elkies_good_reduction.m

magma-hjlppz-bad: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_hjlppz_bad_reduction.m

magma-finite-audit: verify-magma-generated
	$(MAGMA) -b verification/magma/certify_finite_audit.m

paper:
	$(MAKE) -C paper qa

clean-paper:
	$(MAKE) -C paper clean
