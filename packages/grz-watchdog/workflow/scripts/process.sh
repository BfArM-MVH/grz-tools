#!/usr/bin/env bash
set -euo pipefail

submission_id="${snakemake_wildcards[submission_id]}"
inbox="${snakemake_wildcards[inbox]}"
grzctl_config="${snakemake_input[grzctl_config_path]}"
output_dir="${snakemake_params[output_dir]}"
log_stdout="${snakemake_log[stdout]}"
log_stderr="${snakemake_log[stderr]}"

# if snakemake_params[custom_ca_cert] exists, use it for the Prüfbericht API
if [ -n "${snakemake_params[custom_ca_cert]:-}" ]; then
	export REQUESTS_CA_BUNDLE="${snakemake_params[custom_ca_cert]}"
fi

# The workflow runs the detailed QC workflow as a job of its own, see the rule qc.
export GRZ_DETAILED_QC__AUTO_RUN=false

# grzctl process downloads the unredacted metadata into its output directory.
# Its progress logs stay there, so that a rerun skips the files that are already staged.
trap 'rm -rf "${output_dir}/metadata"' EXIT

show_submission() {
	grzctl --config "${grzctl_config}" db submission show --json "${submission_id}" 2>/dev/null
}

# The states that this run adds come after this many, which tells its failure from one of an earlier run.
# A new submission is not in the database yet.
states_before=$(show_submission | jq '.states | length' || echo 0)

# grzctl process handles the DB state transitions itself: PROCESSING → PROCESSED, then REPORTING → REPORTED.
# The rule clean cleans the inbox, after the detailed QC of a selected submission.
if grzctl --config "${grzctl_config}" process \
	--submission-id "${submission_id}" \
	--inbox "${inbox}" \
	--output-dir "${output_dir}" \
	--threads "${snakemake[threads]}" \
	--no-clean-inbox \
	>"$log_stdout" 2>"$log_stderr"; then
	if [[ $(show_submission | jq '.selected_for_qc') == "true" ]]; then
		outcome="with_qc"
	else
		outcome="without_qc"
	fi
else
	status=$?
	failure_reason=$(show_submission | jq --raw-output --argjson before "$states_before" \
		'.states[$before:] | last | select(.state == "Error") | .failure_reason // empty' || true)
	case "$failure_reason" in
	# The LE has to act on these, see packages/grzctl/docs/error-handling.md.
	# So such a failure is an expected outcome and not an error of the workflow.
	file_not_found | validation_error | decryption_error | duplicate_tang | duplicate_initial)
		outcome="rejected ${failure_reason}"
		# The rule succeeds, so this line is what shows the rejection in the output of Snakemake.
		echo "REJECTED: submission ${submission_id} (${failure_reason}), see ${log_stderr}" >&2
		;;
	*)
		exit "$status"
		;;
	esac
fi

echo "$outcome" >"${snakemake_output[outcome]}"
