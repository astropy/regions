# Licensed under a 3-clause BSD style license - see LICENSE.rst
import re
import textwrap

import asdf
import pytest
import yaml
from asdf import schema as asdf_schema
from asdf import treeutil
from asdf.exceptions import ValidationError
from asdf.testing.helpers import yaml_to_asdf

from regions.io.asdf.tests.helpers import (ignore_datatype_warning,
                                           load_resource, manifest_tags,
                                           schema_paths)

# The asdf schema validator records the nodes it has already validated
# in a single context shared by all threads, so concurrent validation
# can skip checks or report spurious errors. See
# https://github.com/asdf-format/asdf/issues/2154.
pytestmark = pytest.mark.thread_unsafe(
    reason='asdf schema validation is not thread-safe')

# Matches the top-level YAML tag that opens a schema example.
EXAMPLE_TAG_PATTERN = re.compile(r'!<([^>]+)>')


def test_schemas_load():
    """
    Test that all schemas can be loaded.
    """
    schema_files = schema_paths()
    assert schema_files
    for fsch in schema_files:
        sch = asdf_schema.load_schema(fsch)
        asdf_schema.check_schema(sch)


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
        schema = load_resource(schema_uri)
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


MANIFEST_TAGS = manifest_tags()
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


def _validate_yaml(text):
    """
    Validate a tagged YAML node against the schema of its tag.
    """
    buff = yaml_to_asdf(f'example: {text.strip()}')
    tagged_tree = asdf.util.load_yaml(buff, tagged=True)
    asdf_schema.validate(tagged_tree, asdf.AsdfFile(), reading=True)


def test_schema_examples_validate():
    """
    Test that every schema example validates against its schema.

    The pytest-asdf-plugin schema tests are collected only from the
    source tree, so they do not run against an installed copy of the
    package. This test runs in both cases.
    """
    for schema_uri in dict.fromkeys(MANIFEST_TAGS.values()):
        for example in _iter_examples(load_resource(schema_uri)):
            _validate_yaml(_example_text(example))


@pytest.mark.parametrize('node', [
    '{x: 1, y: 2}',
    '{x: [1.0, 2.0], y: [3.0, 4.0]}',
    '{x: 1.0, y: [3.0, 4.0]}',
    '{x: !core/ndarray-1.1.0 {data: [1, 2], datatype: int64, shape: [2]},'
    ' y: !core/ndarray-1.1.0 {data: [3, 4], datatype: int64, shape: [2]}}',
], ids=['integers', 'lists', 'number_and_list', 'integer_arrays'])
def test_pixcoord_schema_valid(node):
    """
    Test that the pixcoord schema accepts numbers, lists of numbers, and
    arrays of real numbers.
    """
    _validate_yaml(f'!<{PIXCOORD_TAG}> {node}')


@pytest.mark.parametrize(('node', 'match'), [
    ('{x: 1.0}', "'y' is a required property"),
    ('{x: 1.0, y: 2.0, z: 3.0}', 'Additional properties are not allowed'),
    ('{x: a, y: 2.0}', 'is not valid under any of the given schemas'),
    ('{x: true, y: 2.0}', 'is not valid under any of the given schemas'),
    ('{x: [a, b], y: [1.0, 2.0]}',
     'is not valid under any of the given schemas'),
    ('{x: !core/ndarray-1.1.0 {data: [a, b]}, y: 2.0}',
     'is not valid under any of the given schemas'),
    ('{x: !core/ndarray-1.1.0'
     ' {data: [1.0, 2.0], datatype: complex128, shape: [2]}, y: 2.0}',
     'is not valid under any of the given schemas'),
], ids=['missing_y', 'extra_property', 'string', 'boolean', 'string_list',
        'string_array', 'complex_array'])
@ignore_datatype_warning
def test_pixcoord_schema_invalid(node, match):
    """
    Test that the pixcoord schema rejects missing or unknown properties
    and values that are not real numbers.
    """
    with pytest.raises(ValidationError, match=match):
        _validate_yaml(f'!<{PIXCOORD_TAG}> {node}')


def test_manifest_consistent():
    """
    Test that tag_uris in the manifest match the schema_uris.
    """
    mismatch = {}
    for item in MANIFEST_TAGS.items():
        tag, schema_uri = item
        if tag.split('/')[-1] != schema_uri.split('/')[-1]:
            mismatch[tag] = schema_uri
    if mismatch:
        raise AssertionError(f'Found tags not matching schema id: {mismatch}')
