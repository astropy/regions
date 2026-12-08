# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Helpers for the regions ASDF tests.
"""

import importlib.resources

import pytest
import yaml
from asdf import get_config

from regions.io.asdf import resources
from regions.io.asdf.extension import REGIONS_MANIFEST_URIS

# Before version 6.0, asdf applies the datatype validator to every node
# and warns when the node is not an array. For a number or a list, the
# validator runs only after the other alternatives in the pixcoord
# schema have failed, so the warning accompanies only invalid values.
ignore_datatype_warning = pytest.mark.filterwarnings(
    'ignore:Use of the datatype validator:DeprecationWarning')


def load_resource(uri):
    """
    Load a YAML resource registered with ASDF.

    Parameters
    ----------
    uri : str
        The URI of the schema or manifest.

    Returns
    -------
    resource : dict
        The parsed resource.
    """
    return yaml.safe_load(get_config().resource_manager[uri])


def manifest_tags():
    """
    Map each tag URI defined by the regions manifests to its schema.
    """
    tags = {}
    for manifest_uri in REGIONS_MANIFEST_URIS:
        for tag in load_resource(manifest_uri)['tags']:
            tags[tag['tag_uri']] = tag['schema_uri']
    return tags


def schema_paths():
    """
    Return the paths of all regions schema files.
    """
    schema_dir = importlib.resources.files(resources) / 'schemas'
    return sorted(schema_dir.rglob('*.yaml'))
