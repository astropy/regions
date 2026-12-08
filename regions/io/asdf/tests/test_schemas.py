# Licensed under a 3-clause BSD style license - see LICENSE.rst
import importlib
import re
import textwrap

import asdf
import pytest
import yaml
from asdf import get_config, treeutil
from asdf import schema as asdf_schema

from ..extension import REGIONS_MANIFEST_URIS

# Matches the top-level YAML tag that opens a schema example.
EXAMPLE_TAG_PATTERN = re.compile(r'!<([^>]+)>')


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


def _load_resource(uri):
    """
    Load a YAML resource registered with ASDF.
    """
    return yaml.safe_load(get_config().resource_manager[uri])


def _iter_examples(schema):
    """
    Yield each entry of every ``examples`` block in a schema.
    """
    for node in treeutil.iter_tree(schema):
        if isinstance(node, dict) and isinstance(node.get('examples'), list):
            yield from node['examples']


def _example_text(example):
    """
    Return the example source from a schema ``examples`` entry.

    Entries are ``[description, text]``, or ``[description, version,
    text]`` when an ASDF Standard version is pinned.
    """
    return example[2] if len(example) > 2 else example[-1]


def _manifest_tags():
    """
    Map each tag URI defined by the regions manifests to its schema.
    """
    tags = {}
    for manifest_uri in REGIONS_MANIFEST_URIS:
        for tag in _load_resource(manifest_uri)['tags']:
            tags[tag['tag_uri']] = tag['schema_uri']
    return tags


def _schema_example_tags(schema):
    """
    Yield the ``(index, tag)`` of every example in a schema.

    ``tag`` is `None` if the example is not tagged.
    """
    for index, example in enumerate(_iter_examples(schema)):
        text = _example_text(example).strip()
        match = EXAMPLE_TAG_PATTERN.match(text)
        yield index, match[1] if match else None


def _example_tags(manifest_tags):
    """
    Collect the top-level tag of every example in every schema.

    Returns a list of ``(schema_uri, example_index, tag)`` tuples, where
    ``tag`` is `None` if the example is not tagged.
    """
    examples = []
    for schema_uri in dict.fromkeys(manifest_tags.values()):
        schema = _load_resource(schema_uri)
        examples.extend((schema_uri, index, tag)
                        for index, tag in _schema_example_tags(schema))
    return examples


PIXCOORD_URI = 'asdf://astropy.org/regions/schemas/pixcoord-1.0.0'
PIXCOORD_TAG = 'tag:astropy.org:regions/pixcoord-1.0.0'
OTHER_SCHEMA_URI = 'asdf://astropy.org/regions/schemas/other-1.0.0'


def _pixcoord_schema(schema_uri, example_tag):
    """
    Build a ``PixCoord`` schema with the given ``id`` whose single
    example carries ``example_tag``.

    ``example_tag`` is `None` for an untagged example.
    """
    body = 'x: 1.0\ny: 2.0\n'
    if example_tag is not None:
        body = f'!<{example_tag}>\n' + textwrap.indent(body, '  ')
    example = textwrap.indent(body, ' ' * 6).rstrip()
    return f"""%YAML 1.1
---
$schema: "http://stsci.edu/schemas/yaml-schema/draft-01"
id: "{schema_uri}"
title: Pixel coordinates
examples:
  -
    - A PixCoord object with x=1.0 and y=2.0.
    - |
{example}
type: object
...
"""


MANIFEST_TAGS = _manifest_tags()
EXAMPLE_TAGS = _example_tags(MANIFEST_TAGS)
EXAMPLE_IDS = [f'{uri.rsplit("/", 1)[-1]}-example{index}'
               for uri, index, _ in EXAMPLE_TAGS]


def _check_example_tag(schema_uri, index, tag):
    """
    Check that a schema example carries the manifest tag of the schema
    that contains it.
    """
    assert tag is not None, f'{schema_uri} example {index} is untagged'
    assert tag in MANIFEST_TAGS, f'{tag} is not defined in the manifest'
    assert MANIFEST_TAGS[tag] == schema_uri, (
        f'{tag} is defined by a different schema')


@pytest.mark.parametrize(('schema_uri', 'index', 'tag'), EXAMPLE_TAGS,
                         ids=EXAMPLE_IDS)
def test_example_tag_in_manifest(schema_uri, index, tag):
    """
    Test that each schema example is tagged with the manifest tag of the
    schema that contains it.

    The ASDF schema example self-tests validate a tagged tree, so the
    schema applied to an example is selected by its tag. An unrecognized
    tag selects no schema at all, which makes the example self-test pass
    without validating anything.
    """
    _check_example_tag(schema_uri, index, tag)


@pytest.mark.parametrize(('schema_uri', 'example_tag', 'match'), [
    (PIXCOORD_URI, None, 'example 0 is untagged'),
    (PIXCOORD_URI, 'tag:astropy.org:regions/pixcord-1.0.0',
     'is not defined in the manifest'),
    (OTHER_SCHEMA_URI, PIXCOORD_TAG, 'is defined by a different schema')],
    ids=['untagged', 'misspelled', 'other_schema'])
def test_invalid_example_tag_is_detected(schema_uri, example_tag, match):
    """
    Test that a schema example carrying an invalid tag is rejected.

    The tag is extracted from the schema source, so this exercises the
    same path as the schemas registered by the manifests.
    """
    schema = yaml.safe_load(_pixcoord_schema(schema_uri, example_tag))
    [(index, tag)] = _schema_example_tags(schema)
    assert tag == example_tag

    with pytest.raises(AssertionError, match=match):
        _check_example_tag(schema['id'], index, tag)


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
