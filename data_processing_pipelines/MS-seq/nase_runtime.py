"""Check search and decoy configuration before executing OpenMS.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import os
import shutil
import xml.etree.ElementTree as ET


def executable(name):
    variables = {"NucleicAcidSearchEngine": "CLASSIC_NASE_EXECUTABLE",
                 "DecoyDatabase": "DECOY_DATABASE_EXECUTABLE"}
    requested = os.environ.get(variables[name], name)
    resolved = shutil.which(requested)
    if not resolved:
        raise RuntimeError(f"Cannot find {name} executable: {requested}")
    return resolved


def tool_settings(path, name):
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as exc:
        raise ValueError(f"Invalid XML in {path}: {exc}") from exc
    settings = root.find(f"./NODE[@name='{name}']/NODE[@name='1']")
    if settings is None or not any(item.tag in ("ITEM", "ITEMLIST") for item in settings.iter()):
        raise ValueError(f"{path} must contain settings for {name}:1")
    return settings


def check_decoy_ini(path):
    # DecoyDatabase defaults to protein if the type is absent.
    settings = tool_settings(path, "DecoyDatabase")
    if settings.find("ITEM[@name='type'][@value='RNA']") is None:
        raise ValueError(f"{path} must specify DecoyDatabase type RNA for an RNA search")
    return settings


def check_nase_ini(path, *, enhanced=False):
    settings = tool_settings(path, "NucleicAcidSearchEngine")
    # The two engines share a TOPP name. Their parameter file version strings
    # also vary with the build date, so check engine-specific options instead.
    if enhanced:
        if (settings.find("NODE[@name='oligo']/ITEM[@name='legacy_stage8_digestion']") is not None
                or settings.find("NODE[@name='fdr']/ITEM[@name='max_decoy_reshuffle_attempts']") is not None):
            raise ValueError(f"{path} uses classic NASE settings. For trna use --profile or a NeoNASE INI.")
    else:
        groups = {node.get("name") for node in settings.findall("NODE")}
        if (groups.intersection({"candidates", "rescoring", "background", "graph", "routes", "diagnostic"})
                or settings.find("NODE[@name='scoring']/ITEM[@name='method'][@value='route']") is not None
                or settings.find("NODE[@name='oligo']/ITEM[@name='cleavage_model']") is not None):
            raise ValueError(f"{path} uses NeoNASE settings. Use trna or supply a classic NASE INI.")
    return settings
