#!/usr/bin/env python

import re
import numpy as np
import pandas as pd
from heudiconv.heuristics.reproin import parse_series_spec
import logging
from datetime import timedelta
from utils.constants import (
    ALLOWED_DATATYPES,
    ANAT_SUFFIX_CASE,
    ACQ_PARAMS,
    OPTIONAL_ACQ_PARAMS,
    ACQ_PARAMS_FALLBACK,
    SBREF_DELTA,
    FMAP_DELTA,
    REC_DELTA,
    FMAP_SUFFIXES,
    IGNORE_SCANS,
    DWI_SUFFIXES_IGNORE,
)

log = logging.getLogger(__name__)


_NIFTI_DERIV_RE = re.compile(r"(?:_ph|_e[2-9]|_imaginary|_real|_magnitude[2-9])\.nii")
_NIFTI_ECHO_RE = re.compile(r"_e\d+(_ph)?\.nii")
_MSV_RE = re.compile(r"(?i)msv(\d+)")
_DIR_RE = re.compile(r"(?i)(?<![A-Za-z])(AP|PA|LR|RL)(?![A-Za-z])")

# Shape of each dict in acq_df["nifti_files"]; keys = file_df columns, values = dict keys
_NIFTI_FILE_FIELDS = {
    "file.file_id": "file_id",
    "file.name": "name",
    "file.tags": "tags",
    "file.info.SeriesDescription": "SeriesDescription",
    "ImageType": "ImageType",
    "file.info.EchoTime": "EchoTime",
    "magnitude_type": "magnitude_type",
}


def _magnitude_type(name: str):
    if "_e1.nii" in name or "_magnitude1.nii" in name:
        return 1
    if "_e2.nii" in name or "_magnitude2.nii" in name:
        return 2
    return None


def _combine_image_type(image_type, image_type_text):
    """Merges ImageType and ImageTypeText into one list, dropping duplicates.
    Returns image_type unchanged if neither is a list."""
    combined = []
    for val in (image_type, image_type_text):
        if isinstance(val, list):
            combined += [x for x in val if x not in combined]
    return combined or image_type


def build_acq_df(file_df: pd.DataFrame) -> pd.DataFrame:
    """Reduces a per-file dataframe to one row per acquisition.

    Uses the canonical nifti as the base row (first non-derivative nifti, or
    first alphabetically if all are derivatives). Falls back to the first
    dicom row when an acquisition has no niftis. Attaches a nifti_files
    list-of-dicts column and has_bval / has_bvec presence flags so downstream
    stages never need to fall back to the raw file_df.
    """
    # Per-acquisition lookups
    types_by_acq = file_df.groupby("acquisition.id")["file.type"].apply(set)
    dicom_rows = (
        file_df[file_df["file.type"] == "dicom"].groupby("acquisition.id").first()
    )

    niftis = file_df[file_df["file.type"] == "nifti"].copy()
    niftis["ImageType"] = [
        _combine_image_type(*vals)
        for vals in zip(
            niftis["file.info.ImageType"], niftis["file.info.ImageTypeText"]
        )
    ]
    niftis["magnitude_type"] = niftis["file.name"].apply(_magnitude_type)
    niftis["_is_deriv"] = niftis["file.name"].str.contains(
        _NIFTI_DERIV_RE, regex=True, na=False
    )

    # Build nifti_files list-of-dicts in a single pass
    records = (
        niftis[list(_NIFTI_FILE_FIELDS)]
        .rename(columns=_NIFTI_FILE_FIELDS)
        .to_dict(orient="records")
    )
    nifti_files: dict = {}
    for acq_id, rec in zip(niftis["acquisition.id"], records):
        nifti_files.setdefault(acq_id, []).append(rec)

    # Pick canonical row per acquisition (non-deriv preferred, then alphabetical)
    canonical_niftis = (
        niftis.sort_values(["_is_deriv", "file.name"])
        .drop_duplicates("acquisition.id", keep="first")
        .set_index("acquisition.id")
    )
    no_nifti_rows = dicom_rows.loc[
        dicom_rows.index.difference(canonical_niftis.index)
    ].copy()
    no_nifti_rows["file.info.SeriesDescription"] = no_nifti_rows[
        "file.info.header.dicom.SeriesDescription"
    ]
    no_nifti_rows["ImageType"] = no_nifti_rows["file.info.header.dicom.ImageType"]
    acq_df = pd.concat([canonical_niftis, no_nifti_rows])

    # Backfill fields that only exist on dicom
    for field in (
        "AcquisitionTime",
        "AcquisitionDate",
        "AcquisitionDateTime",
        "MRAcquisitionType",
    ):
        col = f"file.info.header.dicom.{field}"
        acq_df[col] = acq_df.index.map(dicom_rows[col])

    # Attach derived columns
    acq_df["nifti_files"] = acq_df.index.map(lambda acq_id: nifti_files.get(acq_id, []))
    acq_df["has_bval"] = types_by_acq.apply(lambda s: "bval" in s).reindex(
        acq_df.index, fill_value=False
    )
    acq_df["has_bvec"] = types_by_acq.apply(lambda s: "bvec" in s).reindex(
        acq_df.index, fill_value=False
    )
    type_counts = file_df.groupby(["acquisition.id", "file.type"]).size().unstack()
    for file_type in ("bval", "bvec"):
        counts = type_counts.get(file_type, pd.Series(dtype=int))
        acq_df["n_" + file_type] = counts.reindex(acq_df.index).fillna(0).astype(int)

    # Drop file-level + internal columns
    drop_cols = (
        "file.file_id",
        "file.type",
        "file.name",
        "file.tags",
        "file.created",
        "file.info.ImageType",
        "file.info.ImageTypeText",
        "_is_deriv",
        "magnitude_type",
    )
    acq_df = acq_df.drop(columns=[c for c in drop_cols if c in acq_df.columns])

    return acq_df.reset_index()


def check_pydeface(acq_df: pd.DataFrame) -> pd.DataFrame:
    """Removes subjects with any Structural T1 or T2 acquisitions containing a
    nifti without the 'pydeface' tag, unless the acquisition's reproin ends with
    _ignore-BIDS."""
    acq_df = acq_df.copy()

    is_struct = acq_df["file.classification.Intent"].apply(
        lambda x: type(x) is list and "Structural" in x
    ) & acq_df["file.classification.Measurement"].apply(
        lambda x: type(x) is list and ("T1" in x or "T2" in x)
    )
    no_pydeface_df = acq_df[
        is_struct
        & acq_df["nifti_files"].apply(
            lambda files: any("pydeface" not in f["tags"] for f in files)
        )
        & ~acq_df["reproin"].str.endswith("_ignore-BIDS", na=False)
    ]

    acq_df = acq_df[~acq_df["subject.label"].isin(no_pydeface_df["subject.label"])]
    if not no_pydeface_df.empty:
        log.warning(
            "The following subjects contain T1/T2 acquisition(s) without the 'pydeface' tag "
            "and will be skipped: \n%s"
            % no_pydeface_df[["subject.label", "acquisition.label"]].to_string()
        )

    return acq_df


def check_nifti_presence(acq_df: pd.DataFrame) -> pd.DataFrame:
    """Removes subjects with any MR acquisitions missing niftis, unless the
    acquisition's reproin ends with _ignore-BIDS."""
    acq_df = acq_df.copy()

    no_nii_df = acq_df[
        (acq_df["file.modality"] == "MR")
        & (acq_df["nifti_files"].apply(len) == 0)
        & ~acq_df["reproin"].str.endswith("_ignore-BIDS", na=False)
    ]

    acq_df = acq_df[~acq_df["subject.label"].isin(no_nii_df["subject.label"])]
    if not no_nii_df.empty:
        log.warning(
            "The following subjects contain acquisition(s) without nifti(s): "
            "\n%s" % no_nii_df[["subject.label", "acquisition.label"]].to_string()
        )

    return acq_df


def _is_multi_echo(files: list) -> bool:
    names = [f["name"] for f in files]
    return len(names) > 1 and all(_NIFTI_ECHO_RE.search(n) for n in names)


def check_nifti_count(acq_df: pd.DataFrame) -> pd.DataFrame:
    """Sets error for subjects with any acquisitions containing more than one nifti,
    unless the acquisition's reproin ends with _ignore-BIDS. func and fmap acquisitions
    may have multiple niftis if they're all echoes (_e1, _e2, ...). Run after add_rec,
    which ignores extra recon/echo acquisitions."""
    acq_df = acq_df.copy()

    n_files = acq_df["nifti_files"].apply(len)
    all_echoes = acq_df["nifti_files"].apply(_is_multi_echo)
    allows_echoes = acq_df["reproin"].str.match("func|fmap", na=False)
    multi_df = acq_df[
        (n_files > 1)
        & ~(allows_echoes & all_echoes)
        & ~acq_df["reproin"].str.endswith("_ignore-BIDS", na=False)
    ]

    for subject, group in multi_df.groupby("subject.label"):
        err_msg = "Subject %s has acquisitions with multiple niftis: %s" % (
            subject,
            group["acquisition.label"].tolist(),
        )
        log.error(err_msg)
        acq_df.loc[acq_df["subject.label"] == subject, "error"] = err_msg

    return acq_df


def check_bval_count(acq_df: pd.DataFrame) -> pd.DataFrame:
    """Sets error for subjects with any acquisitions containing more bval or bvec files
    than niftis, unless the acquisition's reproin ends with _ignore-BIDS."""
    acq_df = acq_df.copy()

    n_nifti = acq_df["nifti_files"].apply(len)
    multi_df = acq_df[
        ((acq_df["n_bval"] > n_nifti) | (acq_df["n_bvec"] > n_nifti))
        & ~acq_df["reproin"].str.endswith("_ignore-BIDS", na=False)
    ]

    for subject, group in multi_df.groupby("subject.label"):
        err_msg = "Subject %s has acquisitions with multiple bval/bvec pairs: %s" % (
            subject,
            group["acquisition.label"].tolist(),
        )
        log.error(err_msg)
        acq_df.loc[acq_df["subject.label"] == subject, "error"] = err_msg

    return acq_df


def _log_reasons(acq_df: pd.DataFrame, masks: dict, msg: str, max_examples: int):
    """Logs msg with the number of subjects for each combination of reasons in masks
    (reason -> boolean mask over acq_df), with up to max_examples examples."""
    flagged_df = acq_df[pd.concat(masks, axis=1).any(axis=1)]
    if flagged_df.empty:
        return
    reasons = {}
    for subject, group in flagged_df.groupby("subject.label"):
        reason = ", ".join(t for t, mask in masks.items() if mask[group.index].any())
        example = "%s/%s" % (subject, group["acquisition.label"].iloc[0])
        reasons.setdefault(reason, []).append(example)
    width = max(map(len, reasons))
    rows = [
        "%5d  %s  e.g. %s"
        % (len(subs), reason.ljust(width), ", ".join(subs[:max_examples]))
        for reason, subs in sorted(reasons.items(), key=lambda x: -len(x[1]))
    ]
    log.warning(msg % (flagged_df["subject.label"].nunique(), "\n".join(rows)))


def ignore_unsupported(acq_df: pd.DataFrame, max_examples: int = 3) -> pd.DataFrame:
    """Adds _ignore-BIDS to derived acquisitions (DERIVED in ImageType), 2D and PD anats
    and ASL/perfusion, spectroscopy, phase-contrast flow (RETRO in ImageType), QSM, SWI,
    multi-echo GRE, TOF angio and neuromelanin acquisitions, which aren't supported yet.
    Clears the times of sessions where any other acquisition lacks one, so they're
    ordered by SeriesNumber, and removes subjects lacking both. Logs the number of
    subjects for each combination of reasons, with up to max_examples examples."""
    acq_df = acq_df.copy()

    def has_class(field, value):
        return (
            acq_df["file.classification." + field]
            .apply(lambda x: isinstance(x, list) and value in x)
            .astype(bool)
        )

    def has_image_type(value):
        return acq_df["ImageType"].apply(lambda x: isinstance(x, list) and value in x)

    def label_has(pattern):
        return acq_df["acquisition.label"].str.contains(pattern, case=False, na=False)

    is_kept = ~acq_df["reproin"].str.endswith("_ignore-BIDS", na=False)
    unsupported = {
        "derived": has_image_type("DERIVED"),
        # PERFUSION in ImageType catches DSC series, e.g. GOBRAIN hemo, even when a site
        # labeled them anat
        "ASL/perfusion": acq_df["reproin"].str.startswith("asl", na=False)
        | has_image_type("PERFUSION"),
        "spectroscopy": has_class("Intent", "Spectroscopy"),
        # Retrospectively gated, e.g. csf_flow, OSPCMRI and PC_flow series
        "phase-contrast flow": has_image_type("RETRO"),
        "QSM": has_class("Intent", "QSM"),
        "SWI": has_class("Features", "SWI"),
        "TOF angio": label_has(r"(?:^|[_\s-])tof(?:[_\s-]|$)"),
        "neuromelanin": label_has("neuromelanin|t1_tse_lc"),
        # Breathing-challenge task BOLD, despite rsfMRI labels
        "breathhold/hypercapnia task": label_has("breathhold|hypercapnia"),
        # 2D anats aren't kept, except the high-res hippocampal T2w
        "2D anat": acq_df["reproin"].str.startswith("anat-", na=False)
        & ~acq_df["reproin"].str.contains("_acq-hippocampus", na=False)
        & acq_df.apply(_is_2d, axis=1),
        "proton density": acq_df["reproin"].str.startswith("anat-PD", na=False),
        # T2*/QSM source, which the classifier sometimes calls T1 or T2
        "multi-echo GRE": acq_df["reproin"].str.startswith("anat-", na=False)
        & acq_df["file.info.ScanningSequence"].eq("GR")
        & acq_df["nifti_files"].apply(_is_multi_echo),
    }
    unsupported = {t: mask & is_kept for t, mask in unsupported.items()}
    _log_reasons(
        acq_df,
        unsupported,
        "%d subjects have derived or unsupported acquisitions, which will be "
        "ignored:\n%s",
        max_examples,
    )
    is_unsupported = pd.concat(unsupported, axis=1).any(axis=1)
    acq_df.loc[is_unsupported, "reproin"] += "_ignore-BIDS"

    # Some sites' data arrive with times stripped. Sessions missing any are ordered by
    # SeriesNumber instead, which needs every acquisition to have one
    no_time = acq_df["acq_datetime"].isna() & is_kept & ~is_unsupported
    no_order = no_time & acq_df["file.info.SeriesNumber"].isna()
    _log_reasons(
        acq_df,
        {"no acquisition time or series number": no_order},
        "%d subjects have acquisitions without an acquisition time or series number "
        "and will be skipped:\n%s",
        max_examples,
    )
    no_order_subjects = acq_df.loc[no_order, "subject.label"]
    acq_df = acq_df[~acq_df["subject.label"].isin(no_order_subjects)]
    by_series = acq_df["session.id"].isin(acq_df.loc[no_time, "session.id"])
    if by_series.any():
        log.info(
            "Ordering these subjects' sessions by SeriesNumber, since they have "
            "acquisitions without an acquisition time: %s"
            % sorted(acq_df.loc[by_series, "subject.label"].unique())
        )
    acq_df.loc[by_series, "acq_datetime"] = pd.NaT
    return acq_df


def check_anat_presence(file_df: pd.DataFrame) -> pd.DataFrame:
    """Removes sessions that have no anatomical acquisitions"""
    file_df = file_df.copy()

    no_anat_df = file_df.groupby("session.id").filter(
        lambda x: not x["reproin"].str.startswith("anat", na=False).any()
    )

    file_df = file_df[~file_df["session.id"].isin(no_anat_df["session.id"].unique())]

    if not no_anat_df.empty:
        log.warning(
            "The following sessions have no anatomical acquisitions and will be skipped: "
            "\n%s"
            % no_anat_df[["subject.label", "session.label", "session.id"]]
            .drop_duplicates()
            .to_string()
        )

    return file_df


def _add_dir(reproin: str, label: str) -> str:
    """Appends a dir- entity if label contains exactly one phase-encoding direction."""
    dirs = {d.upper() for d in _DIR_RE.findall(label)}
    if len(dirs) == 1:
        return reproin + "_dir-" + dirs.pop()
    return reproin


def reproin_filter(row: pd.Series) -> str:
    """Returns the acquisition's reproin label. Anat scans from versioned protocols,
    e.g. "Sagittal 3D FLAIR (MSV22)", get acq-msv<NN> to tell them apart from the
    site's own scans of the same type."""
    reproin = _reproin_filter(row)
    label = row["file.info.SeriesDescription"]
    if not isinstance(label, str):
        label = row["acquisition.label"]
    msv = _MSV_RE.search(label)
    if msv and reproin.startswith("anat-") and "_acq-" not in reproin:
        reproin += "_acq-msv" + msv[1]
    return reproin


def _is_axial(iop) -> bool:
    """Whether the slices (from DICOM ImageOrientationPatient) are closest to axial"""
    if not isinstance(iop, list) or len(iop) != 6:
        return False
    return np.abs(np.cross(iop[:3], iop[3:])).argmax() == 2


def _is_2d(row: pd.Series) -> bool:
    """From the DICOM MRAcquisitionType tag, falling back to the classifier's feature"""
    mr_type = row.get("file.info.header.dicom.MRAcquisitionType")
    if isinstance(mr_type, str) and mr_type:
        return mr_type.upper() == "2D"
    features = row["file.classification.Features"]
    return isinstance(features, list) and "2D" in features


def _add_2d(label: str, is_2d: bool) -> str:
    # 2D T2ws and FLAIRs, like 2D T1ws, are told apart from 3D ones
    if is_2d and label in ("anat-T2w", "anat-FLAIR"):
        return label + "_acq-2D"
    return label


def _reproin_filter(row: pd.Series) -> str:
    label = row["file.info.SeriesDescription"]
    if not isinstance(label, str):
        label = row["acquisition.label"]
    label_lower = label.lower()

    # Utilize acq label if already in reproin format. Otherwise, create a reproin label
    label_re = re.sub(r"_\d$", "", label_lower)
    label_ignore = label + "_ignore-BIDS"
    # Phase images of complex-valued BOLD (e.g. for NORDIC) are labeled part-phase, and
    # add_part labels their magnitude part-mag
    is_phase = isinstance(row.get("ImageType"), list) and "P" in row["ImageType"]
    # 2D T1ws (e.g. t1_fld2d) are told apart from the 3D T1w (MPRAGE)
    features = row["file.classification.Features"]
    is_2d = _is_2d(row)
    t1w = "anat-T1w_acq-2D" if is_2d else "anat-T1w"
    # Faster, angled copy of a site's mprage_sag_NS_g2
    if "mprage_sag_ns_g3_perp" in label_lower:
        t1w = "anat-T1w_acq-g3perp"
    # Longer-TI variant of the usual T1w_MPR_vNav_4e (TI 0.831 s)
    elif "t1w_mpr_vnav_4e" in label_lower and row["file.info.InversionTime"] == 1:
        t1w = "anat-T1w_acq-TI1000"
    # 3D T1ws with an axial slab are told apart from the usual sagittal ones
    elif not is_2d and _is_axial(row["file.info.ImageOrientationPatientDICOM"]):
        t1w = "anat-T1w_acq-axial"
    # Physio series aren't supported yet. _RR series are non-normalized duplicates of
    # the series acquired at the same time
    if (
        label_re in IGNORE_SCANS
        or "t1_tse_lc" in label_lower
        # Sagittal HASTE localizer
        or "haste_sag_loc" in label_lower
        # ASL isn't supported yet, so neither are its M0s and spin-echo fieldmaps
        or "pcasl" in label_lower or "acq-asl" in label_lower
        or label_re.endswith(("physiolog", "_pmu"))
        or re.search(r"_rr(_sbref)?$", label_re)
    ):
        return label_ignore
    if "highreshippocampus" in label_lower:
        return "anat-T2w_acq-hippocampus"
    # UCSF resting-state BOLD; the _PA series is a single reverse-PE volume
    if label_re == "cmrr_bold_2.2mm_mb6":
        return "func_task-rest_dir-AP"
    if label_re == "cmrr_bold_2.2mm_mb6_sbref":
        return "sbref"

    # Protocol-comparison sessions tag series with the protocol's site, e.g.
    # func-bold_resting_dir-AP_washU, which becomes the acq label
    site = re.search(r"_(washU|ucsb)(?=_sbref$|$)", label, re.I)
    if site:
        label = label[: site.start()] + label[site.end() :]
    try:
        # '-run-' isn't valid reproin; heudiconv would fold it into the previous entity
        validator = parse_series_spec(label.replace("-run-", "_run-"))
    except IndexError:
        validator = {}
    if validator and site:
        validator["acq"] = site[1]
    if (
        validator
        and validator["datatype"] == "anat"
        and "datatype_suffix" not in validator
    ):
        validator = None

    if validator:
        if validator["datatype"] not in ALLOWED_DATATYPES:
            return label_ignore
        if validator.get("datatype_suffix") == "scout":
            return label_ignore
        if validator["datatype"] == "dwi" and label_re.endswith(DWI_SUFFIXES_IGNORE):
            return label_ignore
        if validator["datatype"] == "func":
            # Labels like func-bold_resting have no task- entity, so it ends up in "bids"
            task = validator.get("task") or validator.get("bids", "")
            if task and (
                "rest" in task.lower()
                or "rsfmri" in task.lower()
                or task.lower() == "rs"
            ):
                validator["task"] = "rest"
            else:
                return label_ignore

        new_label = validator["datatype"]
        if validator.get("datatype_suffix") and validator["datatype_suffix"] != "None":
            # Drop scanner-appended words, e.g. "anat-T1w RMS"
            suffix = validator["datatype_suffix"].partition(" ")[0]
            suffix = ANAT_SUFFIX_CASE.get(suffix.lower(), suffix)
            new_label += "-" + suffix
        if validator.get("task") and validator["task"] != "None":
            new_label += "_task-" + validator["task"]
        if validator.get("acq") and validator["acq"] != "None":
            acq = validator["acq"]
            # Site-named copy of the ADNI3 HighResHippocampus protocol labeled
            # acq-hippocampus elsewhere
            if acq.lower() == "adni3hippocampus":
                acq = "hippocampus"
            # GOBRAIN's 2D T1 (labeled T1s), T2 and dark-fluid T2 (a FLAIR) get acq-2D
            # below like other 2D anats
            if acq.lower().startswith("gobrain"):
                if "darkfluid" in acq.lower():
                    new_label = "anat-FLAIR"
                elif new_label == "anat-T1s":
                    new_label = "anat-T1w"
            # Vendor name some sites put in fieldmap labels; it doesn't distinguish anything
            elif acq.lower() != "siemens":
                new_label += "_acq-" + acq
        if validator["datatype"] in ("func", "dwi", "fmap"):
            new_label = _add_dir(new_label, label)
        if is_phase and validator["datatype"] == "func":
            new_label += "_part-phase"
        if new_label == "anat-T1w":
            return t1w
        return _add_2d(new_label, is_2d)
    else:
        measurement = row["file.classification.Measurement"]
        intent = row["file.classification.Intent"]

        if label_re.endswith(
            ("setter", "tensor", "tensor_b0", "neuromelanin")
        ):
            return label_ignore
        elif intent and ("Localizer" in intent or "Spectroscopy" in intent):
            return label_ignore
        elif label_lower.startswith(("se_distortion", "abcd_topup")):
            return _add_dir("fmap", label)
        # Short reverse-PE DWI series used for distortion correction, e.g. CLARiTI's
        # single-b0 _pa
        elif "short_fm" in label_lower or re.search(r"multishell.*_pa$", label_re):
            return _add_dir("fmap", label)
        elif measurement and "Perfusion" in measurement:
            return "asl"
        # Reduced-FOV (ZOOMit) DWI variants, and their reverse-PE b0 maps (named HF...)
        elif "zoomit" in label_lower and not label_re.endswith(DWI_SUFFIXES_IGNORE):
            variant = re.sub(r"[^a-z0-9]", "", label_lower.split("zoomit")[1])
            if "hf" in variant and "b0" in variant:
                return "fmap-epi_acq-zoomit%s_dir-HF" % variant
            return "dwi_acq-zoomit" + variant
        elif intent and "Structural" in intent:
            # Some FLAIRs (e.g. CLARiTI's) are classified as T2 without the FLAIR feature
            if (features and "FLAIR" in features) or re.search(
                "flair|dark-fluid", label_lower
            ):
                return _add_2d("anat-FLAIR", is_2d)
            elif measurement:
                if "T1" in measurement:
                    return t1w
                elif "T2" in measurement:
                    # e.g. T2_Hires_hpc_coronal_perp
                    if "hipp" in label_lower or re.search(r"(^|_)hpc(_|$)", label_lower):
                        return "anat-T2w_acq-hippocampus"
                    else:
                        return _add_2d("anat-T2w", is_2d)
                elif "Diffusion" in measurement:
                    if not label_re.endswith(DWI_SUFFIXES_IGNORE):
                        # Siemens' clinical DTI (MDDW), labeled by direction count
                        # to tell it apart from research DWI in the same session
                        mddw = re.search(r"mddw_(\d+)", label_lower)
                        if mddw:
                            return _add_dir("dwi_acq-%sdir" % mddw[1], label)
                        # CLARiTI's full multi-shell scan and its shorter
                        # reverse-PE half
                        part = re.search(r"multishell.*_(full|half)(_|$)", label_lower)
                        if part:
                            return _add_dir("dwi_acq-" + part[1], label)
                        # Multi-shell protocol acquired one shell per series
                        shell = re.search(r"dti_2mm_m3p2_b(\d+)", label_lower)
                        if shell:
                            return _add_dir("dwi_acq-b" + shell[1], label)
                        return _add_dir("dwi", label)
        elif (
            intent
            and "Functional" in intent
            # CMRR spin-echo EPI is a distortion fieldmap, not BOLD
            and not str(row["file.info.PulseSequenceDetails"]).endswith("mbep2d_se")
            and label_lower
            and ("rest" in label_lower or "rsfmri" in label_lower)
        ):
            return _add_dir("func_task-rest", label) + ("_part-phase" if is_phase else "")
        elif intent and "Fieldmap" in intent:
            return _add_dir("fmap", label)
        elif not intent and not measurement and "sbref" in label_lower:
            # Placeholder; add_sbref relabels it from its matched func/dwi acquisition
            return "sbref"

    return label_ignore


def rm_acq_labels(df: pd.DataFrame()) -> pd.DataFrame():
    """Removes certain blacklisted acq labels from reproin columns when appropriate."""
    df = df.copy()

    df["reproin_no_acq"] = df["reproin"].apply(
        lambda x: re.sub("_acq-.*?(_|$)", r"\1", x)
    )
    if df["reproin"].equals(df["reproin_no_acq"]):
        return df

    df["validator"] = df["reproin"].apply(lambda x: parse_series_spec(x.lower()))
    df["acq"] = df["validator"].apply(lambda x: x.get("acq"))
    df["datatype_suffix"] = df["validator"].apply(lambda x: x.get("datatype_suffix"))
    group_df = df.groupby("reproin_no_acq")[df.columns]

    for _, group in group_df:
        mm_matches = group[group["acq"].str.match(r"^\d+[.p]?\d+mm$", na=False)]
        if not mm_matches.empty:
            if (len(mm_matches) == len(group)) and (mm_matches["acq"].nunique() == 1):
                df.loc[mm_matches.index, "reproin"] = mm_matches["reproin_no_acq"]
            continue

        mprage_matches = group[
            (group["acq"] == "mprage") & (group["datatype_suffix"] == "t1w")
        ]
        space_matches = group[
            (group["acq"] == "space") & (group["datatype_suffix"] == "t2w")
        ]

        for matches in (mprage_matches, space_matches):
            if not matches.empty:
                if len(matches) == len(group):
                    df.loc[matches.index, "reproin"] = matches["reproin_no_acq"]

    return df


def classify_fmap_acq(image_type_list: list) -> str:
    """Determines the type of fieldmap file (phase, magnitude or diffusion) based on
    the presence of corresponding strings in the ImageType dict."""
    if not isinstance(image_type_list, list) or not image_type_list:
        return None
    elif "M" in image_type_list:
        return "magnitude"
    elif "P" in image_type_list:
        return "phase"
    elif "DIFFUSION" in image_type_list:
        return "diffusion"
    elif "FMRI" in image_type_list:
        return "fmri"


def get_runs(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    run_df = df.sort_values(by=["acq_datetime", "file.info.SeriesNumber"])
    n_digits = max(2, len(str(run_df.shape[0])))
    padded_list = [str(n).zfill(n_digits) for n in range(1, run_df.shape[0] + 1)]
    run_df.insert(run_df.shape[1], "run", padded_list)
    return run_df


def _geometry(row: pd.Series):
    """Returns an acquisition's nifti matrix and in-plane voxel size, or None if
    unknown. Slice spacing isn't used since it's unreliable in some fieldmaps."""
    pixdim = row.get("file.info.header.nifti.pixdim")
    shape = tuple(row.get("file.info.header.nifti.dim.%d" % i) for i in (1, 2, 3))
    if not isinstance(pixdim, list) or len(pixdim) < 3:
        return None
    if any(pd.isna(n) for n in shape):
        return None
    return tuple(int(n) for n in shape), [abs(v) for v in pixdim[1:3]]


def _same_geometry(a, b) -> bool:
    return (
        a is not None
        and b is not None
        and a[0] == b[0]
        and all(abs(x - y) <= 0.02 for x, y in zip(a[1], b[1]))
    )


def _closest_in_time(times: dict, acq_datetime) -> list:
    """Returns the fieldmap groups with an acquisition nearest to acq_datetime (or
    series number), or none if times are unknown."""
    gaps = {name: (t - acq_datetime).abs().min() for name, t in times.items()}
    gaps = {name: gap for name, gap in gaps.items() if pd.notna(gap)}
    if not gaps:
        return []
    closest = min(gaps.values())
    return [name for name, gap in gaps.items() if gap == closest]


def match_fmaps(df: pd.DataFrame, fmap_df: pd.DataFrame) -> pd.DataFrame:
    """For each kept scan in the session that fieldmaps can correct, keeps the epi and
    gre fieldmap groups that best match it: those sharing its matrix and in-plane voxel
    size, else those whose type suits its datatype (gre suits bold), else any. Among
    those, only the ones acquired closest to it are kept, or all if times are unknown.
    Sets fmap_acq of epi groups from the datatypes they were kept for, and ignores
    groups no scan kept."""
    fmap_df = fmap_df.copy()
    match_df = fmap_df[fmap_df["fmap_acq"].notna() | fmap_df["is_gre"]]
    if match_df.empty:
        return fmap_df

    grouped = match_df.groupby("group")
    types = {
        name: "gre" if group["is_gre"].iloc[0] else group["fmap_acq"].iloc[0]
        for name, group in grouped
    }
    geos = {name: _geometry(group.iloc[0]) for name, group in grouped}
    # Sessions without times are ordered by SeriesNumber
    has_times = df["acq_datetime"].notna().all()
    order = "acq_datetime" if has_times else "file.info.SeriesNumber"
    times = {name: group[order] for name, group in grouped}

    datatype_acqs = {"func": "bold", "dwi": "dwi", "asl": "asl"}
    targets = df[
        df["reproin"].str.startswith(tuple(datatype_acqs), na=False)
        & ~df["reproin"].str.contains("sbref", case=False, na=False)
    ]

    kept_for = {name: set() for name in types}
    for _, row in targets.iterrows():
        acq = datatype_acqs[row["reproin"].split("-")[0].split("_")[0]]
        geo = _geometry(row)
        suits = {acq, "gre"} if acq == "bold" else {acq}
        tiers = (
            [n for n, g in geos.items() if _same_geometry(g, geo)],
            [n for n, t in types.items() if t in suits],
            list(types),
        )
        candidates = next(tier for tier in tiers if tier)
        closest = _closest_in_time(
            {n: times[n] for n in candidates}, row[order]
        )
        for name in closest or candidates:
            kept_for[name].add(acq)

    for name, group_index in grouped.groups.items():
        acqs = kept_for[name]
        if len(acqs) == 1 and types[name] != "gre":
            fmap_df.loc[group_index, "fmap_acq"] = acqs.pop()
        elif not acqs:
            is_kept = ~fmap_df.loc[group_index, "reproin"].str.endswith("_ignore-BIDS")
            fmap_df.loc[group_index[is_kept], "reproin"] += "_ignore-BIDS"
            fmap_df.loc[group_index, "fmap_acq"] = None

    return fmap_df


def timestamp_group(
    df: pd.DataFrame, delta: timedelta, series_gap: int
) -> pd.DataFrame:
    """Groups rows in a dataframe that fall within a time delta, or, in sessions
    without times, whose SeriesNumbers are at most series_gap apart. Returns a df with
    added 'time_diff' and 'group' columns"""
    df = df.copy()
    if df["acq_datetime"].isna().any():
        df = df.sort_values(by="file.info.SeriesNumber")
        df["time_diff"] = pd.NaT
        df["group"] = (df["file.info.SeriesNumber"].diff() > series_gap).cumsum()
        return df
    df = df.sort_values(by="acq_datetime")
    df["time_diff"] = df["acq_datetime"].diff().fillna(pd.Timedelta(seconds=0))
    df["group"] = (df["time_diff"] > delta).cumsum()
    return df


def get_case_four(group: pd.DataFrame(), fmap_file_types: dict, subject: str):
    group = group.copy()

    if not fmap_file_types["diffusion"].empty:
        non_phase = fmap_file_types["diffusion"]

        if not group["has_bval"].any() or not group["has_bvec"].any():
            err_msg = "Subject %s has diffusion fmaps without bval/bvecs." % subject
            log.error(err_msg)
            group.loc[:, "error"] = err_msg
            return group

        group["fmap_acq"] = "dwi"
    elif not fmap_file_types["magnitude"].empty:
        non_phase = fmap_file_types["magnitude"]
        group["fmap_acq"] = "bold"
    elif not fmap_file_types["fmri"].empty:
        non_phase = fmap_file_types["fmri"]
        group["fmap_acq"] = "bold"

    non_phase["direction"] = (
        non_phase["file.info.SeriesDescription"]
        .str.extract(r"(?i).*(LR|RL|AP|PA)(?=[^a-zA-Z0-9]|$)")[0]
        .str.upper()
    )
    # A pair whose labels name only one direction (e.g. cmrr_mbep2d_se and
    # cmrr_mbep2d_se_PA) gives the other the opposite one, if their PE is reversed
    pe = non_phase["file.info.PhaseEncodingDirection"]
    if (
        len(non_phase) == 2
        and non_phase["direction"].count() == 1
        and pe.notna().all()
        and pe.nunique() == 2
        and pe.str.rstrip("-").nunique() == 1
    ):
        opposite = {"AP": "PA", "PA": "AP", "LR": "RL", "RL": "LR"}
        known = non_phase["direction"].dropna().iloc[0]
        non_phase["direction"] = non_phase["direction"].fillna(opposite[known])

    if non_phase["direction"].isnull().any():
        err_msg = "Subject %s has acquisition with 2 epis but no direction." % subject
        log.error(err_msg)
        group.loc[:, "error"] = err_msg
        return group
    elif len(non_phase) == 2 and len(non_phase["acquisition.id"].unique()) == 1:
        err_msg = "Subject %s has 2 epis in one acquisition." % subject
        log.error(err_msg)
        group.loc[:, "error"] = err_msg
        return group

    reproin_mapping = non_phase.groupby("acquisition.id")[non_phase.columns].apply(
        lambda x: "fmap-epi_dir-" + x["direction"].iloc[0]
    )
    # BIDS epi fieldmaps have no phase image
    is_phase = group["fmap_file_type"] == "phase"
    phase_reproin = group.loc[is_phase, "reproin"] + "_ignore-BIDS"
    group.loc[:, "reproin"] = group["acquisition.id"].map(reproin_mapping)
    group.loc[is_phase, "reproin"] = phase_reproin

    return group


def add_fmap(df: pd.DataFrame()):
    df = df.copy()
    if df.empty:
        return df

    fmap_df = df[df["reproin"].str.startswith("fmap")]

    if fmap_df.empty:
        return df.reset_index(drop=True)

    subject = df["subject.label"].iloc[0]

    fmap_related_df = df[df["reproin"].str.startswith(("asl", "func", "dwi"), na=False)]
    if fmap_related_df.empty:
        df.loc[fmap_df.index, "reproin"] += "_ignore-BIDS"
        return df.reset_index(drop=True)

    df["fmap_group"] = None
    df["fmap_file_type"] = None
    fmap_df = fmap_df.copy()
    fmap_df["reproin_dict"] = fmap_df["reproin"].apply(lambda x: parse_series_spec(x))

    # The file type below comes from one nifti per acquisition, so an acquisition
    # with both magnitude and phase niftis would be misclassified
    is_mixed = fmap_df["nifti_files"].apply(
        lambda files: {"magnitude", "phase"}
        <= {classify_fmap_acq(f["ImageType"]) for f in files}
    )
    if is_mixed.any():
        err_msg = (
            "Subject %s has fieldmap acquisitions with both magnitude and phase files: %s"
            % (subject, fmap_df.loc[is_mixed, "acquisition.label"].tolist())
        )
        log.error(err_msg)
        df.loc[:, "error"] = err_msg
        return df.reset_index(drop=True)

    # Determine fieldmap file types (magnitude, phase, etc.)
    fmap_df["fmap_file_type"] = fmap_df["ImageType"].apply(classify_fmap_acq)
    if fmap_df["fmap_file_type"].isna().all():
        err_msg = (
            "Subject %s doesn't contain any files with proper ImageType." % subject
        )
        log.error(err_msg)
        df.loc[:, "error"] = err_msg
        return df.reset_index(drop=True)

    # One row per nifti, since the cases below count magnitude/phase files
    fmap_df = (
        fmap_df.explode("nifti_files")
        .dropna(subset=["nifti_files"])
        .reset_index(drop=True)
    )
    fmap_df["file.name"] = fmap_df["nifti_files"].str["name"]
    fmap_df["magnitude_type"] = fmap_df["nifti_files"].str["magnitude_type"]

    # Group acquisitions by timestamp, keeping diffusion b0 fieldmaps apart from
    # e.g. a GRE fieldmap acquired right after them
    is_dwi = fmap_df["fmap_file_type"] == "diffusion"
    fmap_df = pd.concat(
        # A PhysioLog series can come between a pair's series
        timestamp_group(g, FMAP_DELTA, series_gap=2)
        for _, g in fmap_df.groupby(is_dwi)
    ).sort_values(["acq_datetime", "file.info.SeriesNumber"])
    fmap_df["group"] = fmap_df["group"].astype(str) + is_dwi.map(
        {True: "_dwi", False: ""}
    )
    fmap_df["fmap_acq"] = None
    fmap_df["is_gre"] = False

    # Determine bids fmap case and assign reproin labels
    for name, group in fmap_df.groupby("group"):
        if (
            group.iloc[-1]["acq_datetime"] - group.iloc[0]["acq_datetime"]
        ) > FMAP_DELTA:
            err_msg = "Fieldmap group in subject %s spans more than %s" % (
                subject,
                FMAP_DELTA,
            )
            log.error(err_msg)
            df.loc[:, "error"] = err_msg
            return df.reset_index(drop=True)
        elif (
            group["reproin_dict"]
            .apply(
                lambda x: "datatype_suffix" in x
                and x["datatype_suffix"] in FMAP_SUFFIXES
            )
            .all()
        ):
            # BIDS epi fieldmaps have no phase image
            is_epi_phase = (group["fmap_file_type"] == "phase") & group[
                "reproin_dict"
            ].apply(lambda x: x.get("datatype_suffix") == "epi")
            if is_epi_phase.any():
                group.loc[is_epi_phase, "reproin"] += "_ignore-BIDS"
                fmap_df.update(group)
            continue

        magnitude = group[group["fmap_file_type"] == "magnitude"]
        phase = group[group["fmap_file_type"] == "phase"]
        diffusion = group[group["fmap_file_type"] == "diffusion"]
        fmri = group[group["fmap_file_type"] == "fmri"]
        fmap_file_types = {
            "magnitude": magnitude,
            "phase": phase,
            "diffusion": diffusion,
            "fmri": fmri,
        }

        if magnitude.empty and diffusion.empty and fmri.empty:
            err_msg = (
                "Subject %s has fieldmaps with no magnitude, diffusion or fmri files."
                % subject
            )
            log.error(err_msg)
            group.loc[:, "error"] = err_msg
        elif sum((magnitude.empty, diffusion.empty, fmri.empty)) < 2:
            err_msg = (
                "Subject %s has fieldmap(s) with more than one type of files." % subject
            )
            log.error(err_msg)
            group.loc[:, "error"] = err_msg
        elif not magnitude.empty:
            if len(magnitude) > 2:
                err_msg = (
                    "Subject %s has fieldmap(s) with > 2 magnitude files." % subject
                )
                log.error(err_msg)
                group.loc[:, "error"] = err_msg
            elif len(phase) > 2:
                err_msg = "Subject %s has fieldmap(s) with > 2 phase files." % subject
                log.error(err_msg)
                group.loc[:, "error"] = err_msg
            elif len(phase) in (1, 2):
                pattern = re.compile(
                    r"(?i)(spinecho|(^|[^a-zA-Z0-9])se($|[^a-zA-Z0-9])|(?-i:AP|PA))"
                )
                magnitude = magnitude.copy()
                magnitude["spinecho"] = magnitude["file.info.SeriesDescription"].str.match(
                    pattern
                )
                num_spinecho = len(magnitude[magnitude["spinecho"]])
                series_desc = magnitude["file.info.SeriesDescription"]

                if num_spinecho not in (0, len(magnitude)):
                    err_msg = (
                        "Subject %s has magnitude(s) that are both spinecho and not."
                        % subject
                    )
                    log.error(err_msg)
                    group.loc[:, "error"] = err_msg
                elif num_spinecho == len(magnitude) and (
                    series_desc.str.contains("AP").sum()
                    == series_desc.str.contains("PA").sum()
                ):
                    # Case 4
                    group = get_case_four(group, fmap_file_types, subject)
                elif magnitude["magnitude_type"].isna().any():
                    err_msg = (
                        "Subject %s has magnitude(s) not matching expected filenames."
                        % subject
                    )
                    log.error(err_msg)
                    group.loc[:, "error"] = err_msg
                elif len(phase) == 1:
                    # Case 1
                    group["is_gre"] = True
                else:
                    # Case 2; curate-bids would name both phases phasediff
                    # group["reproin"] = "fmap-gre"
                    err_msg = "Subject %s has two-phase fieldmaps." % subject
                    log.error(err_msg)
                    group.loc[:, "error"] = err_msg
            elif len(phase) == 0:
                # Case 4
                group = get_case_four(group, fmap_file_types, subject)
        else:
            # Case 4
            group = get_case_four(group, fmap_file_types, subject)

        fmap_df.update(group)

    fmap_df = match_fmaps(df, fmap_df)

    # Fieldmaps for different targets (e.g. dwi and bold) would otherwise share a
    # label and be numbered as runs of one another
    if fmap_df["fmap_acq"].nunique() > 1:
        has_acq = fmap_df["fmap_acq"].notna() & ~fmap_df["reproin"].str.endswith(
            "_ignore-BIDS"
        )
        fmap_df.loc[has_acq, "reproin"] += "_acq-" + fmap_df.loc[has_acq, "fmap_acq"]

    # Map per-nifti results back onto acquisitions. fmap_group and fmap_file_type are
    # used by add_run so that acquisitions from the same fieldmap (e.g. magnitude and
    # phase) share a run but get distinct labels
    fmap_mapping = fmap_df.groupby("acquisition.id")[
        ["reproin", "error", "group", "fmap_file_type"]
    ].first()
    df = df.set_index("acquisition.id")
    df["fmap_group"] = df.index.map(fmap_mapping["group"])
    df["fmap_file_type"] = df.index.map(fmap_mapping["fmap_file_type"])
    reproin_mapping = fmap_mapping["reproin"].dropna()
    df["reproin"] = df["reproin"].where(
        ~df.index.isin(reproin_mapping.index), df.index.map(reproin_mapping)
    )
    errors = fmap_mapping["error"][fmap_mapping["error"].fillna("") != ""]
    if not errors.empty:
        df.loc[errors.index, "error"] = errors

    return df.reset_index()


def add_rec(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    # SBRefs are excluded since they're paired with their DWI by add_sbref
    rec_df = df[
        df["reproin"].str.startswith(("anat", "asl", "dwi"))
        & ~df["file.info.SeriesDescription"].str.contains("sbref", case=False, na=False)
    ]

    if rec_df.empty:
        return df

    rec_df = (
        rec_df.groupby("reproin")[rec_df.columns]
        .apply(lambda x: timestamp_group(x, REC_DELTA, series_gap=1))
        .reset_index(drop=True)
    )

    subject = df["subject.label"].iloc[0]

    # Note: need to handle ASL/Angio (eg sub-G5GRGM)
    for i, group in rec_df.groupby(["reproin", "group"]):
        if len(group) == 1:
            continue
        # Grouped by SeriesNumber, since times are missing. Recons differ in ImageType,
        # so identical ones are separate scans, e.g. runs acquired back to back
        same_type = group["ImageType"].astype(str).nunique() == 1
        if group["acq_datetime"].isna().all() and same_type:
            continue

        reproin = group["reproin"].iloc[0]

        rec_type_dict = {
            "norm": {"NORM"},
            "dis": {"DIS3D", "DIS2D"},
            "rms": {"MEAN"},
        }
        for label, keywords in rec_type_dict.items():
            group[label] = group["ImageType"].apply(
                lambda x: isinstance(x, list) and bool(keywords & set(x))
            )
        # MEMPRAGE: a T1 RMS combine (MEAN) replaces its echo acquisitions
        is_t1 = group["file.classification.Measurement"].apply(
            lambda x: isinstance(x, list) and "T1" in x
        )
        names = group["nifti_files"].apply(lambda files: [f["name"] for f in files])
        is_echoes = names.apply(
            lambda n: len(n) > 1 and all(_NIFTI_ECHO_RE.search(x) for x in n)
        )

        ignore = pd.Series(False, index=group.index)

        if group["norm"].any():
            ignore |= ~group["norm"]
        if group["dis"].any():
            if (~ignore).sum() > 2:
                err_msg = (
                    "Subject %s has more than 2 acquisitions in the same DIS rec group."
                    % subject
                )
                log.error(err_msg)
                df.loc[df["acquisition.id"].isin(group["acquisition.id"]), "error"] = (
                    err_msg
                )
            ignore |= ~group["dis"]
        if (is_t1 & group["rms"]).any():
            ignore |= is_echoes

        ignore_ids = group.loc[ignore, "acquisition.id"]
        df.loc[df["acquisition.id"].isin(ignore_ids), "reproin"] += "_ignore-BIDS"

        if (~ignore).sum() != 1:
            err_msg = (
                "Subject %s does not have exactly 1 included acq in its %s rec group: %s"
                % (subject, reproin, group["acquisition.label"].tolist())
            )
            log.error(err_msg)
            df.loc[df["acquisition.id"].isin(group["acquisition.id"]), "error"] = (
                err_msg
            )

    return df


def _is_empty(val) -> bool:
    if isinstance(val, list):
        return len(val) == 0
    return pd.isna(val)


def _describe_missing_params(
    labels: pd.Series, empty_mask: pd.DataFrame, missing_cols: list
) -> str:
    """Lists each missing parameter with the acquisitions missing it, e.g.
    'EchoTime (rest_1, rest_2)'."""
    return "; ".join(
        "%s (%s)"
        % (col.removeprefix("file.info."), ", ".join(labels[empty_mask[col].values]))
        for col in missing_cols
    )


def _group_mismatched_runs(
    labels: pd.Series, params_df: pd.DataFrame, max_labels: int = 3, max_groups: int = 3
) -> str:
    """Groups runs with identical parameters, e.g. '[T1w_1] vs [T1w_2, T1w_3]'.
    Groups with more than max_labels runs are truncated, e.g. '[T1w_1, T1w_2, +4 more]',
    and more than max_groups groups are truncated, e.g. '[T1w_1] vs [T1w_2] vs +5 more groups'."""
    groups = {}
    for key, label in zip(params_df.astype(str).itertuples(index=False), labels):
        groups.setdefault(tuple(key), []).append(label)
    parts = []
    for lbls in groups.values():
        if len(lbls) > max_labels:
            lbls = lbls[: max_labels - 1] + ["+%d more" % (len(lbls) - max_labels + 1)]
        parts.append("[%s]" % ", ".join(lbls))
    if len(parts) > max_groups:
        n_more = len(parts) - max_groups + 1
        parts = parts[: max_groups - 1] + [
            "+%d more groups (%d runs)" % (n_more, sum(map(len, list(groups.values())[max_groups - 1 :])))
        ]
    return " vs ".join(parts)


def get_acq_params(row: pd.Series) -> pd.Series:
    """Returns ACQ_PARAMS values for a row, falling back through any
    ACQ_PARAMS_FALLBACK paths in order when the top-level field is empty.
    Single-element lists are unwrapped so list-typed fallbacks (e.g.
    InversionTimes) compare equal to scalar top-level fields."""
    result = {}
    for param in ACQ_PARAMS:
        val = row.get(param)
        if _is_empty(val):
            for fallback in ACQ_PARAMS_FALLBACK.get(param, ()):
                val = row.get(fallback)
                if not _is_empty(val):
                    break
        if isinstance(val, list) and len(val) == 1:
            val = val[0]
        result[param] = val
    return pd.Series(result)


def _acq_params_error(run_df: pd.DataFrame, subject: str, reproin: str) -> str:
    """Returns an error message if runs are missing acquisition parameters or don't
    all share them, otherwise an empty string."""
    unique_df = run_df.apply(get_acq_params, axis=1)

    unique_req_df = unique_df[
        [c for c in unique_df.columns if c not in OPTIONAL_ACQ_PARAMS]
    ]
    empty_mask = unique_req_df.map(_is_empty)
    missing_cols = empty_mask.columns[empty_mask.any()].tolist()
    if missing_cols:
        return "Subject %s is missing acquisition parameters for %s: %s" % (
            subject,
            reproin,
            _describe_missing_params(
                run_df["acquisition.label"], empty_mask, missing_cols
            ),
        )

    unique_df = unique_df.apply(
        lambda col: col.map(lambda x: tuple(x) if isinstance(x, list) else x)
    )
    if len(unique_df.drop_duplicates()) > 1:
        return (
            "Subject %s has runs with mismatched acquisition parameters for %s: %s"
            % (
                subject,
                reproin,
                _group_mismatched_runs(run_df["acquisition.label"], unique_df),
            )
        )
    return ""


def add_run(df: pd.DataFrame) -> pd.DataFrame:
    skip_df = df[df["file.info.SeriesDescription"].str.contains("sbref", case=False)]
    run_df = df[~df["acquisition.id"].isin(skip_df["acquisition.id"])]
    subject = df["subject.label"].iloc[0]
    reproin = df["reproin"].iloc[0]

    # Acquisitions sharing a label must share parameters. Fieldmap phase images are
    # compared separately, since they differ from their magnitude in ImageType. SBRefs
    # are compared with each other but numbered by add_sbref
    if reproin.startswith("fmap"):
        is_phase = run_df["fmap_file_type"] == "phase"
        check_dfs = [run_df[~is_phase], run_df[is_phase]]
    else:
        check_dfs = [run_df]
    for check_df in check_dfs + [skip_df]:
        if check_df.shape[0] > 1:
            err_msg = _acq_params_error(check_df, subject, reproin)
            if err_msg:
                log.error(err_msg)
                df.loc[:, "error"] = err_msg
                return df

    # TODO: Handle recs properly (make sure rec pairs get same run number)
    if run_df.shape[0] > 1:
        run_df = get_runs(run_df)

        if run_df["reproin"].iloc[0].startswith("fmap"):
            # Fieldmaps are numbered by add_fmap's timestamp group rather than by
            # acquisition, so e.g. a magnitude and its phase share a run
            if run_df["fmap_group"].nunique() > 1:
                group_runs = get_runs(
                    run_df.drop_duplicates(subset="fmap_group").drop(columns="run")
                ).set_index("fmap_group")["run"]
                run_df["reproin"] = (
                    run_df["reproin"] + "_run-" + run_df["fmap_group"].map(group_runs)
                )
            # Acquisitions in a session can't share a label, so a magnitude and phase
            # in separate acquisitions get a _mag/_phase suffix, which curate-bids
            # ignores since it takes the BIDS suffix from the nifti filenames
            is_dup = run_df["reproin"].duplicated(keep=False)
            if is_dup.any():
                dups = run_df[is_dup]
                if dups.duplicated(["reproin", "fmap_file_type"]).any() or not dups[
                    "fmap_file_type"
                ].isin(("magnitude", "phase")).all():
                    err_msg = (
                        "Subject %s has fieldmap acquisitions that can't be told "
                        "apart: %s"
                        % (subject, dups["acquisition.label"].tolist())
                    )
                    log.error(err_msg)
                    df.loc[:, "error"] = err_msg
                    return df
                run_df.loc[is_dup, "reproin"] += dups["fmap_file_type"].map(
                    {"magnitude": "_mag", "phase": "_phase"}
                )
        else:
            run_df["reproin"] = run_df["reproin"] + "_run-" + run_df["run"]

    return pd.concat([run_df, skip_df])


def add_part(df: pd.DataFrame) -> pd.DataFrame:
    """Labels BOLD acquisitions part-mag if they have part-phase partners, before add_sbref
    so their SBRefs get it too. Partners are paired by run number, so each label must
    have as many phase runs as magnitude runs."""
    df = df.copy()
    is_phase = df["reproin"].str.contains("_part-phase")
    if not is_phase.any():
        return df
    is_bold = df["reproin"].str.startswith("func") & ~df[
        "file.info.SeriesDescription"
    ].str.contains("sbref", case=False)
    base = df["reproin"].str.replace(r"_part-phase|_run-\d+", "", regex=True)
    is_mag = is_bold & ~is_phase & base.isin(base[is_phase])
    n_runs = lambda mask: base[mask].value_counts().sort_index()
    if not n_runs(is_phase).equals(n_runs(is_mag)):
        err_msg = "Subject %s has BOLD phase runs that can't be paired with magnitude: %s" % (
            df["subject.label"].iloc[0],
            df.loc[is_phase, "acquisition.label"].tolist(),
        )
        log.error(err_msg)
        df.loc[:, "error"] = err_msg
        return df
    df.loc[is_mag, "reproin"] += "_part-mag"
    return df


def add_sbref(df: pd.DataFrame()):
    df = df.copy()
    sbref_df = df[df["file.info.SeriesDescription"].str.contains("sbref", case=False)]

    if not sbref_df.empty:
        func_dwi = df[df["reproin"].str.startswith(("func", "dwi"))]
        func_dwi = func_dwi[
            ~func_dwi["file.info.SeriesDescription"].str.contains("sbref", case=False)
            & ~func_dwi["reproin"].str.contains("_part-phase")
        ]

        if (~func_dwi["acq_datetime"].isna()).all() and (
            ~sbref_df["acq_datetime"].isna()
        ).all():
            use_series = False
        elif (~func_dwi["file.info.SeriesNumber"].isna()).all() and (
            ~sbref_df["file.info.SeriesNumber"].isna()
        ).all():
            use_series = True
        else:
            err_msg = (
                "Subject %s contains files relevant to sbref matching that don't contain "
                "acq_datetime or SeriesNumber."
            ) % df.iloc[0]["subject.label"]
            log.error(err_msg)
            df.loc[:, "error"] = err_msg
            return df

        for i, sbref in sbref_df.iterrows():
            match = func_dwi[
                sbref["file.info.ProtocolName"] == func_dwi["file.info.ProtocolName"]
            ].copy()

            if use_series:
                match = match[
                    (
                        match["file.info.SeriesNumber"]
                        - sbref["file.info.SeriesNumber"]
                        == 1
                    )
                ]
            else:
                match["timedelta"] = sbref["acq_datetime"] - match["acq_datetime"]
                match = match[
                    (match["timedelta"] <= SBREF_DELTA)
                    & (match["timedelta"] >= -SBREF_DELTA)
                ]

            if len(match) == 1:
                df.loc[i, "sbref"] = match["acquisition.id"].iloc[0]
                df.loc[i, "reproin"] = (
                    match["reproin"].iloc[0].removesuffix("SBRef") + "_SBRef"
                )
            elif len(match) > 1:
                err_msg = (
                    "%s in subject %s should match exactly 1 bold image, but it matched multiple %s"
                    % (
                        sbref["acquisition.label"],
                        sbref["subject.label"],
                        match["acquisition.label"].tolist(),
                    )
                )
                log.error(err_msg)
                df.loc[i, "error"] = err_msg
            else:
                err_msg = "%s in subject %s didn't match any bold images." % (
                    sbref["acquisition.label"],
                    sbref["subject.label"],
                )
                log.error(err_msg)
                df.loc[i, "error"] = err_msg

    return df


def check_classification(acq_df: pd.DataFrame) -> pd.DataFrame:
    """Sets error for subjects with acquisitions whose classification Intent doesn't
    match their reproin datatype, since curate-bids would silently skip them."""
    acq_df = acq_df.copy()
    expected = acq_df["reproin"].str.extract(r"^([a-z]+)")[0].map(
        {"anat": "Structural", "dwi": "Structural", "func": "Functional", "fmap": "Fieldmap"}
    )
    is_mismatched = pd.Series(
        [
            isinstance(e, str) and not (isinstance(i, list) and e in i)
            for e, i in zip(expected, acq_df["file.classification.Intent"])
        ],
        index=acq_df.index,
        dtype=bool,
    )
    mismatched = acq_df[is_mismatched].groupby("subject.label")["acquisition.label"]
    for subject, labels in mismatched:
        err_msg = (
            "Subject %s has acquisitions whose classification doesn't match their "
            "reproin: %s" % (subject, labels.tolist())
        )
        log.error(err_msg)
        acq_df.loc[acq_df["subject.label"] == subject, "error"] = err_msg

    return acq_df


def check_duplicate_reproin(df: pd.DataFrame()) -> pd.DataFrame():
    """Sets error if multiple acquisitions in the session share a reproin. Ignored
    acquisitions are skipped since they won't be bidsified."""
    df = df.copy()
    is_dup = df["reproin"].duplicated(keep=False) & ~df["reproin"].str.contains(
        "_ignore-BIDS", na=False
    )

    if is_dup.any():
        dups = df[is_dup].groupby("reproin")["acquisition.label"].agg(list)
        err_msg = "Subject %s contains a session with duplicate reproins: %s" % (
            df["subject.label"].iloc[0],
            "; ".join("%s %s" % (reproin, labels) for reproin, labels in dups.items()),
        )
        log.error(err_msg)
        df["error"] = err_msg

    return df
