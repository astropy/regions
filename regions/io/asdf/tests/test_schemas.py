# Licensed under a 3-clause BSD style license - see LICENSE.rst
import importlib
import re

import asdf
from asdf import schema as asdf_schema

from .. import extension

# Matches the top-level YAML tag that opens a schema example.
EXAMPLE_TAG_PATTERN = re.compile(r'!<([^>]+)>')


def collect_extension_tags():
    """
    Collect the tags from all registered extensions, i.e. manifests.
    """
    ext_tags = []
    exts = extension.get_extensions()
    for e in exts:
        ext_tags.extend(e.tags)
    tags = [tag.tag_uri for tag in ext_tags]
    return tags


def collect_schema_files():
    from regions.io import asdf as rasdf
    resource_dir = importlib.resources.files(rasdf) / 'resources' / 'schemas'
    schemas = resource_dir.glob('*.yaml')
    return schemas


def test_schemas_load():
    """
    Test that all schemas can be loaded.
    """
    schema_files = collect_schema_files()
    for fsch in schema_files:
        sch = asdf_schema.load_schema(fsch)
        asdf_schema.check_schema(sch)


def test_example_tags_in_manifest():
    tags_manifest = collect_extension_tags()
    schema_files = collect_schema_files()
    tags = []
    schemas = []
    untagged = []
    for sch in schema_files:
        schema_tree = asdf_schema.load_schema(sch)
        schema_id = schema_tree.get('id', None)
        if 'examples' in schema_tree:
            for example in schema_tree['examples']:
                text = ''.join(example)
                match = EXAMPLE_TAG_PATTERN.search(text)
                if match is None:
                    untagged.append(sch)
                    continue
                tag = match.group(1)
                if tag not in tags_manifest:
                    tags.append(tag)
                if tag.split('/')[-1] != schema_id.split('/')[-1]:
                    schemas.append(sch)
    if untagged:
        raise AssertionError(f'Found untagged examples in: {untagged}')
    if tags:
        raise AssertionError(f'Found example tags not in manifest: {tags}')
    if schemas:
        raise AssertionError(
            f'Found example tags not matching schema id: {schemas}')


def test_manifest_consistent():
    """
    Test that tag_uris in the manifest match the schema_uris.
    """
    tags_schemas = {}
    mismatch = {}
    resource_manager = asdf.get_config().resource_manager
    manifest_uris = [uri for uri in resource_manager if '/manifests/' in uri]
    reg_manifests = [uri for uri in manifest_uris if 'regions' in uri]
    for uri in reg_manifests:
        manifest = asdf_schema.load_schema(uri)
        for tag in manifest['tags']:
            tags_schemas[tag['tag_uri']] = tag['schema_uri']
    for item in tags_schemas.items():
        tag, schema_uri = item
        if tag.split('/')[-1] != schema_uri.split('/')[-1]:
            mismatch[tag] = schema_uri
    if mismatch:
        raise AssertionError(f'Found tags not matching schema id: {mismatch}')
