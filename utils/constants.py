#!/usr/bin/env python

from datetime import timedelta

WAIT_TIMEOUT = 3600 * 2
# Times a failed curate-bids job is resubmitted
BIDS_RETRIES = 3
SBREF_DELTA = timedelta(seconds=40)
FMAP_DELTA = timedelta(seconds=95)
REC_DELTA = timedelta(minutes=1)
DATAVIEW_COLUMNS = {
    "subject.id": str,
    "subject.label": str,
    "session.id": str,
    "session.label": str,
    "session.tags": list,
    "session.info.BIDS": dict,
    "acquisition.label": str,
    "acquisition.id": str,
    "file.info.SeriesDescription": str,
    "file.info.ProtocolName": str,
    "file.info.header.dicom.AcquisitionTime": str,
    "file.info.header.dicom.AcquisitionDate": str,
    "file.info.header.dicom.AcquisitionDateTime": str,
    "file.info.ImageType": list,
    "file.info.ImageTypeText": list,
    "file.info.ManufacturersModelName": str,
    "file.info.SoftwareVersions": str,
    "file.info.ScanningSequence": str,
    "file.info.SequenceVariant": str,
    "file.info.SequenceName": str,
    "file.info.PulseSequenceName": str,
    "file.info.PulseSequenceDetails": str,
    "file.info.PhaseEncodingDirection": str,
    "file.info.SliceThickness": float,
    "file.info.EchoTime": float,
    "file.info.RepetitionTime": float,
    "file.info.FlipAngle": float,
    "file.info.SeriesNumber": int,
    "file.info.InversionTime": float,
    "file.info.BaseResolution": int,
    "file.info.ParallelReductionFactorInPlane": float,
    "file.info.header.nifti.dim.0": int,
    "file.info.header.nifti.dim.1": int,
    "file.info.header.nifti.dim.2": int,
    "file.info.header.nifti.dim.3": int,
    "file.info.header.nifti.pixdim": list,
    "file.info.ImageOrientationPatientDICOM": list,
    "file.info.header.dicom.SeriesDescription": str,
    "file.info.header.dicom.ImageType": list,
    "file.info.header.dicom.MRAcquisitionType": str,
    "file.classification.Intent": list,
    "file.classification.Measurement": list,
    "file.classification.Features": list,
    "file.modality": str,
    "file.file_id": str,
    "file.tags": list,
    "file.type": str,
    "file.created": str,
    "file.name": str,
    "acquisition.timestamp": str,
}
ACQ_PARAMS = (
    "ImageType",
    "file.info.ManufacturersModelName",
    "file.info.SoftwareVersions",
    "file.info.ScanningSequence",
    "file.info.SequenceVariant",
    "file.info.SequenceName",
    "file.info.SliceThickness",
    "file.info.EchoTime",
    "file.info.RepetitionTime",
    "file.info.FlipAngle",
    "file.info.InversionTime",
    "file.info.BaseResolution",
    "file.info.ParallelReductionFactorInPlane",
    "file.info.header.nifti.dim.0",
    "file.info.header.nifti.dim.1",
    "file.info.header.nifti.dim.2",
    "file.info.header.nifti.dim.3",
)

OPTIONAL_ACQ_PARAMS = {
    "file.info.InversionTime",
    "file.info.ParallelReductionFactorInPlane",
    "file.info.BaseResolution",
}

# Fallback paths to try in order when the top-level ACQ_PARAMS field is empty.
ACQ_PARAMS_FALLBACK = {
    "file.info.SequenceName": ("file.info.PulseSequenceName",),
}
ALLOWED_DATATYPES = ("func", "anat", "dwi", "fmap", "asl")
# Map anat datatype_suffix from parse_series_spec (lowercased) to its BIDS suffix.
ANAT_SUFFIX_CASE = {
    "t1w": "T1w",
    "t2w": "T2w",
    "flair": "FLAIR",
    # T2star is deprecated in BIDS
    "t2star": "T2starw",
}
FMAP_SUFFIXES = (
    "gre",
    "epi",
    "phasediff",
    "phase1",
    "phase2",
    "magnitude1",
    "magnitude2",
    "magnitude",
    "fieldmap",
    "m0scan",
)
IGNORE_SCANS = ("bias_bc", "bias_32ch", "bias_bodycoil", "bias_headcoil")
DWI_SUFFIXES_IGNORE = ("adc", "tracew", "fa", "colfa")
