#!/bin/bash

set -e

if [[ -z ${CDOT_DATA_DIR} ]]; then
  echo "You need to set environment variable CDOT_DATA_DIR, pointing to where you ran 'all_transcripts.sh'"
  exit 1
fi

FULL_PATH_TO_SCRIPT="$(realpath "${BASH_SOURCE[-1]}")"
BASE_DIR=$(dirname ${FULL_PATH_TO_SCRIPT})

# Python scripts will import via generate_transcript_data
export PYTHONPATH=${BASE_DIR}/..

CDOT_DATA_VERSION=$(${BASE_DIR}/cdot_json.py --version)
CDOT_RELEASE_NAME=data_v${CDOT_DATA_VERSION}

# The files a release ships, from cdot_transcripts.yaml
RELEASE_ASSET_PATHS=$(${BASE_DIR}/release_assets.py --data-dir "${CDOT_DATA_DIR}")
mapfile -t files <<< "${RELEASE_ASSET_PATHS}"

git fetch --tags
if ! git tag -l "${CDOT_RELEASE_NAME}" | grep -q .; then
  echo "Git repo has no tag of '${CDOT_RELEASE_NAME}'"
  exit 1
fi


if gh release view ${CDOT_RELEASE_NAME}; then
  echo "Release ${CDOT_RELEASE_NAME} exists"
else
  echo "Creating release ${CDOT_RELEASE_NAME}"
  echo "Generating notes..."
  RELEASE_NOTES_FILENAME="/tmp/${CDOT_RELEASE_NAME}.txt"
  echo > ${RELEASE_NOTES_FILENAME} # Clear
  for f in "${files[@]}"; do
    # Wrap each file's notes in a collapsible block so the release page stays compact (issue #106)
    {
      echo "<details><summary>$(basename "$f")</summary>"
      echo ""  # Blank line required for GitHub to render the Markdown inside <details>
      ${BASE_DIR}/cdot_json.py release_notes $f --show-urls
      echo ""
      echo "</details>"
      echo ""  # New line between files
    } >> ${RELEASE_NOTES_FILENAME}
  done
  echo "Creating on GitHub"
  gh release create ${CDOT_RELEASE_NAME} --title=${CDOT_RELEASE_NAME} --notes-file="${RELEASE_NOTES_FILENAME}"
fi

gh release upload "${CDOT_RELEASE_NAME}" "${files[@]}"
