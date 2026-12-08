# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the metadata module.
"""
from types import MappingProxyType

import numpy as np
import pytest

from regions._utils.optional_deps import HAS_MATPLOTLIB
from regions.core.metadata import RegionMeta, RegionVisual
from regions.core.pixcoord import PixCoord
from regions.shapes import (CirclePixelRegion, LinePixelRegion,
                            PointPixelRegion, TextPixelRegion)

META_CLASSES = [(RegionMeta, {'text': 'hello world', 'tag': ['Tag1', 'Tag2']}),
                (RegionVisual, {'color': 'blue', 'fontsize': 12})]

# A value for every RegionVisual key that is valid for the matplotlib
# artists that support the key.
VISUAL_VALUES = {'color': 'red', 'dash': 1, 'dashlist': '8 3', 'fill': True,
                 'font': 'helvetica', 'fontname': 'helvetica',
                 'fontsize': 10, 'fontstyle': 'italic',
                 'fontweight': 'bold', 'labeloff': [1, 1],
                 'labelpos': 'top', 'labelcolor': 'red', 'line': [1, 1],
                 'linestyle': 'dashed', 'linewidth': 2, 'marker': 'x',
                 'markersize': 5, 'symbol': 'x', 'symsize': 5,
                 'symthick': 2, 'textangle': 30, 'textrotate': 1,
                 'usetex': False, 'default_style': 'mpl', 'dashes': (3, 3),
                 'markeredgewidth': 2, 'rotation': 30, 'facecolor': 'red',
                 'edgecolor': 'blue'}


def make_region(artist, visual):
    """
    Make a pixel region that is drawn with the given artist type.
    """
    center = PixCoord(1, 1)
    if artist == 'Patch':
        return CirclePixelRegion(center, 2, visual=visual)
    if artist == 'point':
        return PointPixelRegion(center, visual=visual)
    if artist == 'Text':
        return TextPixelRegion(center, 'text', visual=visual)
    return LinePixelRegion(center, PixCoord(2, 2), visual=visual)


class TestMeta:
    @pytest.mark.parametrize(('cls', 'meta_dict'), META_CLASSES)
    def test_init(self, cls, meta_dict):
        meta = cls(meta_dict)
        assert isinstance(meta, dict)
        for key, val in meta_dict.items():
            assert meta[key] == val

    @pytest.mark.parametrize('seq', [{'text': 'a', 'name': 'b'},
                                     MappingProxyType({'text': 'a',
                                                       'name': 'b'}),
                                     [('text', 'a'), ('name', 'b')],
                                     np.array([['text', 'a'],
                                               ['name', 'b']])])
    def test_init_inputs(self, seq):
        assert RegionMeta(seq) == {'text': 'a', 'name': 'b'}

    def test_init_kwargs(self):
        assert RegionMeta() == {}
        assert RegionMeta(None) == {}
        assert RegionMeta(text='a') == {'text': 'a'}
        meta = RegionMeta({'text': 'a', 'name': 'b'}, text='c')
        assert meta == {'text': 'c', 'name': 'b'}

    @pytest.mark.parametrize(('cls', 'meta_dict'), META_CLASSES)
    def test_copy(self, cls, meta_dict):
        meta = cls(tag=['Tag1']) if cls is RegionMeta else cls(meta_dict)
        meta2 = meta.copy()
        assert isinstance(meta2, cls)
        assert meta2 == meta
        assert meta2 is not meta
        if cls is RegionMeta:
            # The copy is deep.
            meta2['tag'].append('Tag2')
            assert meta['tag'] == ['Tag1']

    @pytest.mark.parametrize(('cls', 'meta_dict'), META_CLASSES)
    def test_invalid_key(self, cls, meta_dict):
        meta = cls(meta_dict)
        match = f"'invalid' is not a valid key for {cls.__name__}"
        with pytest.raises(KeyError, match=match):
            cls({'invalid': 1})
        with pytest.raises(KeyError, match=match):
            cls(invalid=1)
        with pytest.raises(KeyError, match=match):
            meta['invalid'] = 1
        with pytest.raises(KeyError, match=match):
            meta.update({'invalid': 1})
        with pytest.raises(KeyError, match=match):
            meta.update(invalid=1)
        with pytest.raises(KeyError, match=match):
            meta.setdefault('invalid', 1)
        with pytest.raises(KeyError, match=match):
            meta |= {'invalid': 1}
        with pytest.raises(KeyError, match=match):
            meta | {'invalid': 1}
        with pytest.raises(KeyError, match=match):
            {'invalid': 1} | meta
        with pytest.raises(KeyError, match=match):
            cls.fromkeys(['invalid'])
        assert meta == meta_dict

    def test_update(self):
        meta = RegionMeta(text='a')
        meta.update({'text': 'b', 'name': 'c'}, comment='d')
        assert meta == {'text': 'b', 'name': 'c', 'comment': 'd'}
        meta.update([('text', 'e')])
        assert meta['text'] == 'e'

    def test_update_invalid_key_is_atomic(self):
        meta = RegionMeta(text='a')
        with pytest.raises(KeyError, match="'invalid' is not a valid key"):
            meta.update({'text': 'b', 'invalid': 1, 'name': 'c'})
        assert meta == {'text': 'a'}

    def test_update_too_many_args(self):
        with pytest.raises(TypeError, match='at most 1 argument'):
            RegionMeta().update({'text': 'a'}, {'name': 'b'})

    def test_setdefault(self):
        meta = RegionMeta(text='a')
        assert meta.setdefault('text', 'b') == 'a'
        assert meta.setdefault('name', 'c') == 'c'
        assert meta.setdefault('comment') is None
        assert meta == {'text': 'a', 'name': 'c', 'comment': None}

    def test_or_operators(self):
        meta = RegionMeta(text='a')
        result = meta | {'name': 'b'}
        assert isinstance(result, RegionMeta)
        assert result == {'text': 'a', 'name': 'b'}

        result = {'text': 'c', 'name': 'b'} | meta
        assert isinstance(result, RegionMeta)
        assert result == {'text': 'a', 'name': 'b'}

        # The operands are unchanged.
        assert meta == {'text': 'a'}

        meta2 = meta
        meta2 |= {'name': 'b'}
        assert meta2 is meta
        assert meta == {'text': 'a', 'name': 'b'}

    def test_or_operators_invalid_type(self):
        meta = RegionMeta(text='a')
        with pytest.raises(TypeError, match='unsupported operand'):
            meta | 1
        with pytest.raises(TypeError, match='unsupported operand'):
            1 | meta


class TestKeyAliases:
    def test_alias_is_stored_as_valid_key(self):
        visual = RegionVisual({'width': 2, 'point': 'x'})
        assert dict(visual) == {'linewidth': 2, 'symbol': 'x'}

    def test_alias_lookup(self):
        visual = RegionVisual(width=2)
        assert visual['width'] == 2
        assert 'width' in visual
        assert 'point' not in visual
        assert visual.get('width') == 2
        assert visual.get('point') is None
        assert visual.get('point', 'x') == 'x'

    def test_alias_removal(self):
        visual = RegionVisual(width=2, point='x', color='red')
        assert visual.pop('width') == 2
        del visual['point']
        assert visual == {'color': 'red'}
        assert visual.pop('width', 3) == 3
        with pytest.raises(KeyError, match='linewidth'):
            visual.pop('width')
        with pytest.raises(KeyError, match='symbol'):
            del visual['point']

    def test_setdefault_alias_keeps_existing_value(self):
        visual = RegionVisual(linewidth=2)
        assert visual.setdefault('width', 5) == 2
        assert visual == {'linewidth': 2}

    @pytest.mark.parametrize('items', [{'linewidth': 1, 'width': 2},
                                       {'width': 2, 'linewidth': 1}])
    def test_valid_key_takes_precedence_over_alias(self, items):
        assert RegionVisual(items) == {'linewidth': 1}
        visual = RegionVisual()
        visual.update(items)
        assert visual == {'linewidth': 1}


class TestDefineMplKwargs:
    def test_mpl_style(self):
        visual = RegionVisual({'color': 'blue'})

        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': 'blue', 'fill': False}

        kwargs = visual.define_mpl_kwargs('point')
        assert kwargs == {'markeredgecolor': 'blue', 'fillstyle': 'none',
                          'marker': 'o'}

        kwargs = visual.define_mpl_kwargs('Text')
        assert kwargs == {'color': 'blue'}

        kwargs = visual.define_mpl_kwargs('Line2D')
        assert kwargs == {'color': 'blue'}

    @pytest.mark.parametrize('default_style', [None, 'mpl'])
    def test_mpl_style_values(self, default_style):
        visual = RegionVisual(default_style=default_style)
        assert visual.define_mpl_kwargs('Patch') == {'fill': False}

    def test_ds9_style(self):
        visual = RegionVisual(default_style='ds9')

        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': '#00ff00', 'fill': False}

        kwargs = visual.define_mpl_kwargs('Text')
        assert kwargs == {'color': '#00ff00', 'ha': 'center',
                          'va': 'center'}

        kwargs = visual.define_mpl_kwargs('Line2D')
        assert kwargs == {'color': '#00ff00'}

        kwargs = visual.define_mpl_kwargs('point')
        marker = kwargs.pop('marker')
        assert marker not in (None, 'o')
        assert kwargs == {'markeredgecolor': '#00ff00', 'markersize': 11,
                          'fillstyle': 'none'}

    @pytest.mark.parametrize('color', ['green', 'Green', 'GREEN'])
    def test_ds9_style_green(self, color):
        visual = RegionVisual(color=color, default_style='ds9')
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': '#00ff00', 'fill': False}

        # Green is the matplotlib green for the matplotlib style.
        visual = RegionVisual(color=color)
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': color, 'fill': False}

    def test_ds9_style_array_color(self):
        color = np.array([1.0, 0.0, 0.0])
        visual = RegionVisual(color=color, default_style='ds9')
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs['edgecolor'] is color

    @pytest.mark.parametrize(('color', 'expected'), [
        ('2ee6d6', '#2ee6d6'),  # CRTF hex color
        ('2EE6D6', '#2EE6D6'),
        ('#123456789', '#124578'),  # DS9 3 digits per channel
        ('#888800000000', '#880000'),  # DS9 4 digits per channel
        ('#0000AAAA0000', '#00AA00'),
        ('#800', '#800'),
        ('#00aa00', '#00aa00'),
        ('#00aa0080', '#00aa0080'),
        ('blue', 'blue'),
        ('C0', 'C0'),
        ('0.5', '0.5'),
        ((1, 0, 0), (1, 0, 0)),
    ])
    def test_hex_color(self, color, expected):
        visual = RegionVisual(color=color, facecolor=color)
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': expected, 'facecolor': expected,
                          'fill': False}
        assert visual.define_mpl_kwargs('Text') == {'color': expected}
        assert visual.define_mpl_kwargs('Line2D') == {'color': expected}
        kwargs = visual.define_mpl_kwargs('point')
        assert kwargs['markeredgecolor'] == expected

        # The visual metadata are unchanged.
        assert visual == {'color': color, 'facecolor': color}

    @pytest.mark.parametrize('default_style', ['DS9', 'invalid'])
    def test_invalid_default_style(self, default_style):
        visual = RegionVisual(default_style=default_style)
        with pytest.raises(ValueError, match='default_style'):
            visual.define_mpl_kwargs('Patch')

    def test_invalid_artist(self):
        with pytest.raises(ValueError, match='"invalid" is not supported'):
            RegionVisual().define_mpl_kwargs('invalid')

    @pytest.mark.parametrize(('artist', 'visual', 'expected'), [
        ('Patch', {'symsize': 5, 'font': 'helvetica', 'labelpos': 'top',
                   'fontsize': 10, 'dash': 1},
         {'fill': False}),
        ('Patch', {'fill': True, 'facecolor': 'red', 'linewidth': 2,
                   'linestyle': 'dashed'},
         {'fill': True, 'facecolor': 'red', 'linewidth': 2,
          'linestyle': 'dashed'}),
        ('Line2D', {'color': 'red', 'linewidth': 2, 'facecolor': 'blue',
                    'fill': True, 'symbol': 'x'},
         {'color': 'red', 'linewidth': 2}),
        ('point', {'point': 'x'},
         {'marker': 'x', 'fillstyle': 'none'}),
        ('point', {'symsize': 5, 'symthick': 2},
         {'marker': 'o', 'fillstyle': 'none', 'markersize': 5,
          'markeredgewidth': 2}),
        ('point', {'fill': True},
         {'marker': 'o', 'fillstyle': 'full'}),
        ('point', {'fill': False},
         {'marker': 'o', 'fillstyle': 'none'}),
        ('Text', {'font': 'helvetica', 'fontsize': 10, 'fontweight': 'bold',
                  'fontstyle': 'italic', 'textangle': 30, 'linewidth': 2,
                  'fill': True},
         {'family': 'helvetica', 'size': 10, 'weight': 'bold',
          'style': 'italic', 'rotation': 30}),
        ('Text', {'fontstyle': 'roman'}, {'style': 'normal'}),
        ('Text', {'fontstyle': 'bold'},
         {'style': 'normal', 'weight': 'bold'}),
        ('Text', {'fontstyle': 'bold-italic'},
         {'style': 'italic', 'weight': 'bold'}),
        ('Text', {'fontstyle': 'bold', 'fontweight': 'light'},
         {'style': 'normal', 'weight': 'light'}),
    ])
    def test_translation(self, artist, visual, expected):
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    @pytest.mark.parametrize(('artist', 'visual', 'expected'), [
        ('Patch', {'color': 'blue', 'edgecolor': 'red'},
         {'edgecolor': 'red', 'fill': False}),
        ('Patch', {'edgecolor': 'red', 'color': 'blue'},
         {'edgecolor': 'red', 'fill': False}),
        ('point', {'markersize': 3, 'symsize': 5},
         {'markersize': 3, 'marker': 'o', 'fillstyle': 'none'}),
        ('point', {'marker': '+', 'symbol': 'x'},
         {'marker': '+', 'fillstyle': 'none'}),
        ('Text', {'rotation': 10, 'textangle': 30}, {'rotation': 10}),
    ])
    def test_matplotlib_key_takes_precedence(self, artist, visual, expected):
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    @pytest.mark.skipif(not HAS_MATPLOTLIB, reason='matplotlib is required')
    @pytest.mark.parametrize('artist', ['Patch', 'point', 'Text', 'Line2D'])
    def test_valid_keys_are_valid_for_artist(self, artist):
        """
        Test that a region can be plotted with any valid visual key.
        """
        assert set(VISUAL_VALUES) == set(RegionVisual.valid_keys)
        for key, value in VISUAL_VALUES.items():
            region = make_region(artist, {key: value})
            assert region.as_artist() is not None

    @pytest.mark.skipif(not HAS_MATPLOTLIB, reason='matplotlib is required')
    def test_artist_properties(self):
        visual = {'point': '+', 'symsize': 7, 'symthick': 3, 'fill': True}
        artist = make_region('point', visual).as_artist()
        assert artist.get_marker() == '+'
        assert artist.get_markersize() == 7
        assert artist.get_markeredgewidth() == 3
        assert artist.get_fillstyle() == 'full'

        artist = make_region('Text', {'fontstyle': 'bold'}).as_artist()
        assert artist.get_fontstyle() == 'normal'
        assert artist.get_fontweight() == 'bold'
