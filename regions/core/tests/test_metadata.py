# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for the metadata module.
"""
import importlib
import pickle  # nosec B403
from types import MappingProxyType

import numpy as np
import pytest
from astropy.utils.exceptions import AstropyDeprecationWarning

from regions._utils.markers import arrow, boxcircle
from regions._utils.optional_deps import HAS_MATPLOTLIB
from regions.core.metadata import RegionMeta, RegionVisual
from regions.core.pixcoord import PixCoord
from regions.shapes import (CircleAnnulusPixelRegion, CirclePixelRegion,
                            EllipseAnnulusPixelRegion, EllipsePixelRegion,
                            LinePixelRegion, PointPixelRegion,
                            PolygonPixelRegion, RectangleAnnulusPixelRegion,
                            RectanglePixelRegion, RegularPolygonPixelRegion,
                            TextPixelRegion)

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


def draw_region(region, **kwargs):
    """
    Draw a pixel region on a matplotlib canvas and return its artist.
    """
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    try:
        artist = region.plot(ax=ax, **kwargs)
        fig.canvas.draw()
    finally:
        plt.close(fig)
    return artist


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

    def test_or_operator_returns_dict(self):
        meta = RegionMeta(text='a')
        visual = RegionVisual(width=2)

        result = meta | visual
        assert type(result) is dict
        assert result == {'text': 'a', 'linewidth': 2}

        result = {'other': 1} | meta
        assert type(result) is dict
        assert result == {'other': 1, 'text': 'a'}

        # The operands are unchanged.
        assert meta == {'text': 'a'}
        assert visual == {'linewidth': 2}

    def test_ior_operator(self):
        meta = RegionMeta(text='a')
        meta2 = meta
        meta2 |= {'name': 'b'}
        assert meta2 is meta
        assert isinstance(meta, RegionMeta)
        assert meta == {'text': 'a', 'name': 'b'}

    @pytest.mark.parametrize('cls', [RegionMeta, RegionVisual])
    def test_pickle(self, cls):
        meta = cls(line=[1, 1], textrotate=1)
        result = pickle.loads(pickle.dumps(meta))  # nosec B301
        assert type(result) is cls
        assert result == meta


@pytest.mark.parametrize('module_name', ['regions', 'regions.core',
                                         'regions.core.metadata'])
def test_meta_deprecated(module_name):
    module = importlib.import_module(module_name)
    match = 'The Meta class is deprecated'
    with pytest.warns(AstropyDeprecationWarning, match=match):
        meta_cls = module.Meta
    assert issubclass(RegionMeta, meta_cls)
    assert issubclass(RegionVisual, meta_cls)

    match = 'has no attribute'
    with pytest.raises(AttributeError, match=match):
        _ = module.Invalid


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
        with pytest.raises(KeyError, match="^'width'$"):
            visual.pop('width')
        with pytest.raises(KeyError, match="^'point'$"):
            del visual['point']
        with pytest.raises(KeyError, match="^'point'$"):
            visual['point']
        with pytest.raises(KeyError, match="^'symbol'$"):
            visual['symbol']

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

    def test_keyword_overrides_positional(self):
        assert RegionVisual({'linewidth': 1}, width=2) == {'linewidth': 2}
        assert RegionVisual({'width': 1}, linewidth=2) == {'linewidth': 2}
        visual = RegionVisual()
        visual.update({'linewidth': 1}, width=2)
        assert visual == {'linewidth': 2}


class TestDefineMplKwargs:
    def test_mpl_style(self):
        visual = RegionVisual({'color': 'blue'})

        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': 'blue', 'facecolor': 'blue',
                          'fill': False}

        kwargs = visual.define_mpl_kwargs('point')
        assert kwargs == {'color': 'blue', 'fillstyle': 'none',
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
        assert kwargs == {'edgecolor': '#00ff00', 'facecolor': '#00ff00',
                          'fill': False}

        kwargs = visual.define_mpl_kwargs('Text')
        assert kwargs == {'color': '#00ff00',
                          'horizontalalignment': 'center',
                          'verticalalignment': 'center'}

        kwargs = visual.define_mpl_kwargs('Line2D')
        assert kwargs == {'color': '#00ff00'}

        kwargs = visual.define_mpl_kwargs('point')
        assert kwargs.pop('marker') is boxcircle
        assert kwargs == {'color': '#00ff00', 'markersize': 11,
                          'fillstyle': 'none'}

    @pytest.mark.parametrize('color', ['green', 'Green', 'GREEN'])
    def test_ds9_style_green(self, color):
        visual = RegionVisual(color=color, default_style='ds9')
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': '#00ff00', 'facecolor': '#00ff00',
                          'fill': False}

        # Green is the matplotlib green for the matplotlib style.
        visual = RegionVisual(color=color)
        kwargs = visual.define_mpl_kwargs('Patch')
        assert kwargs == {'edgecolor': color, 'facecolor': color,
                          'fill': False}

    def test_ds9_style_green_only_for_colors(self):
        visual = RegionVisual(linestyle='green', default_style='ds9')
        kwargs = visual.define_mpl_kwargs('Line2D')
        assert kwargs == {'color': '#00ff00', 'linestyle': 'green'}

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
        assert kwargs['color'] == expected
        assert kwargs['markerfacecolor'] == expected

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
        ('Patch', {'color': 'red', 'fill': True},
         {'edgecolor': 'red', 'facecolor': 'red', 'fill': True}),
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
        ('point', {'color': 'red', 'fill': True},
         {'color': 'red', 'marker': 'o', 'fillstyle': 'full'}),
        ('point', {'edgecolor': 'blue', 'facecolor': 'red'},
         {'markeredgecolor': 'blue', 'markerfacecolor': 'red',
          'marker': 'o', 'fillstyle': 'none'}),
        ('Text', {'font': 'helvetica', 'fontsize': 10, 'fontweight': 'bold',
                  'fontstyle': 'italic', 'textangle': 30, 'linewidth': 2,
                  'fill': True},
         {'fontfamily': 'helvetica', 'fontsize': 10, 'fontweight': 'bold',
          'fontstyle': 'italic', 'rotation': 30}),
        ('Text', {'fontname': 'times'}, {'fontfamily': 'times'}),
        ('Text', {'fontname': 'times', 'font': 'helvetica'},
         {'fontfamily': 'times'}),
        ('Text', {'fontstyle': 'roman'}, {'fontstyle': 'normal'}),
        ('Text', {'fontstyle': 'ITALIC'}, {'fontstyle': 'italic'}),
        ('Text', {'fontstyle': 'bold'},
         {'fontstyle': 'normal', 'fontweight': 'bold'}),
        ('Text', {'fontstyle': 'Bold'},
         {'fontstyle': 'normal', 'fontweight': 'bold'}),
        ('Text', {'fontstyle': 'bold-italic'},
         {'fontstyle': 'italic', 'fontweight': 'bold'}),
        ('Text', {'fontstyle': 'bold', 'fontweight': 'light'},
         {'fontstyle': 'normal', 'fontweight': 'light'}),
        ('Text', {'fontstyle': 'itatlic_bold'},
         {'fontstyle': 'italic', 'fontweight': 'bold'}),
    ])
    def test_translation(self, artist, visual, expected):
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    @pytest.mark.parametrize(('symbol', 'marker'), [
        ('circle', 'o'), ('box', 's'), ('diamond', 'D'), ('x', 'x'),
        ('cross', '+'), ('arrow', arrow), ('boxcircle', boxcircle),
        ('+', '+'), ('*', '*'), (' ', ' '),
        ('diamond 11 12', 'diamond 11 12')])
    def test_ds9_symbol_name(self, symbol, marker):
        kwargs = RegionVisual(point=symbol).define_mpl_kwargs('point')
        assert kwargs == {'marker': marker, 'fillstyle': 'none'}

    @pytest.mark.parametrize(('visual', 'markersize'), [
        ({'point': 'diamond 11'}, 11),
        ({'point': 'diamond  11'}, 11),
        ({'point': 'diamond 11', 'symsize': 7}, 7),
        ({'point': 'diamond 11', 'markersize': 5}, 5),
    ])
    def test_ds9_symbol_size(self, visual, markersize):
        kwargs = RegionVisual(visual).define_mpl_kwargs('point')
        assert kwargs == {'marker': 'D', 'markersize': markersize,
                          'fillstyle': 'none'}

    @pytest.mark.parametrize(('artist', 'visual', 'expected'), [
        ('Text', {'usetex': 'false'}, {'usetex': False}),
        ('Text', {'usetex': 'False'}, {'usetex': False}),
        ('Text', {'usetex': 'no'}, {'usetex': False}),
        ('Text', {'usetex': 'off'}, {'usetex': False}),
        ('Text', {'usetex': 'none'}, {'usetex': False}),
        ('Text', {'usetex': ''}, {'usetex': False}),
        ('Text', {'usetex': 'true'}, {'usetex': True}),
        ('Text', {'usetex': 'yes'}, {'usetex': True}),
        ('Text', {'usetex': True}, {'usetex': True}),
        ('Text', {'fontsize': '11pt'}, {'fontsize': 11}),
        ('Text', {'fontsize': '10'}, {'fontsize': 10}),
        ('Patch', {'linewidth': '2'}, {'linewidth': 2, 'fill': False}),
        ('Line2D', {'linewidth': '2.5'}, {'linewidth': 2.5}),
        ('point', {'symsize': '3', 'symthick': '2'},
         {'marker': 'o', 'fillstyle': 'none', 'markersize': 3,
          'markeredgewidth': 2}),
        ('Text', {'fontsize': 'large'}, {'fontsize': 'large'}),
        ('Patch', {'fill': 'false'}, {'fill': False}),
        ('Patch', {'fill': 'true'}, {'fill': True}),
        ('Patch', {'fill': '0'}, {'fill': False}),
        ('Patch', {'fill': 1}, {'fill': True}),
        ('point', {'fill': 'false'}, {'marker': 'o', 'fillstyle': 'none'}),
        ('point', {'fill': '1'}, {'marker': 'o', 'fillstyle': 'full'}),
    ])
    def test_string_values(self, artist, visual, expected):
        """
        Test the string values that the CRTF reader stores.
        """
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    @pytest.mark.parametrize(('artist', 'visual', 'expected'), [
        ('Patch', {'color': None, 'default_style': 'ds9'},
         {'edgecolor': '#00ff00', 'facecolor': '#00ff00', 'fill': False}),
        ('Patch', {'fill': None, 'linewidth': None}, {'fill': False}),
        ('point', {'markersize': None, 'symsize': 5},
         {'markersize': 5, 'marker': 'o', 'fillstyle': 'none'}),
        ('point', {'marker': None}, {'marker': 'o', 'fillstyle': 'none'}),
        ('Line2D', {'dashes': None, 'color': 'red'}, {'color': 'red'}),
        ('Text', {'usetex': None, 'rotation': None}, {}),
    ])
    def test_none_value_is_unset(self, artist, visual, expected):
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    @pytest.mark.parametrize(('artist', 'visual', 'expected'), [
        ('Patch', {'color': 'blue', 'edgecolor': 'red'},
         {'edgecolor': 'red', 'facecolor': 'blue', 'fill': False}),
        ('Patch', {'edgecolor': 'red', 'color': 'blue'},
         {'edgecolor': 'red', 'facecolor': 'blue', 'fill': False}),
        ('point', {'markersize': 3, 'symsize': 5},
         {'markersize': 3, 'marker': 'o', 'fillstyle': 'none'}),
        ('point', {'marker': '+', 'symbol': 'x'},
         {'marker': '+', 'fillstyle': 'none'}),
        ('Text', {'rotation': 10, 'textangle': 30}, {'rotation': 10}),
    ])
    def test_matplotlib_key_takes_precedence(self, artist, visual, expected):
        kwargs = RegionVisual(visual).define_mpl_kwargs(artist)
        assert kwargs == expected

    def test_empty_overrides(self):
        kwargs = RegionVisual().define_mpl_kwargs('Patch', overrides={})
        assert kwargs == {'fill': False}


@pytest.mark.skipif(not HAS_MATPLOTLIB, reason='matplotlib is required')
class TestArtist:
    @pytest.mark.parametrize(('artist', 'visual', 'kwargs', 'expected'), [
        ('Text', {'fontsize': 10}, {'size': 20}, {'fontsize': 20}),
        ('Text', {'fontsize': 10}, {'fontsize': 20}, {'fontsize': 20}),
        ('Text', {'fontweight': 'bold', 'default_style': 'ds9'},
         {'ha': 'left', 'weight': 'light'},
         {'color': '#00ff00', 'fontweight': 'light',
          'horizontalalignment': 'left', 'verticalalignment': 'center'}),
        ('Text', {'default_style': 'ds9'},
         {'horizontalalignment': 'left', 'va': 'top'},
         {'color': '#00ff00', 'horizontalalignment': 'left',
          'verticalalignment': 'top'}),
        ('Patch', {'linewidth': 2}, {'lw': 5}, {'linewidth': 5,
                                                'fill': False}),
        ('Patch', {'color': 'blue'}, {'ec': 'red'},
         {'edgecolor': 'red', 'facecolor': 'blue', 'fill': False}),
        ('Patch', {'color': 'blue', 'default_style': 'ds9'},
         {'color': 'red'}, {'color': 'red', 'fill': False}),
        ('Patch', {'facecolor': 'blue', 'edgecolor': 'blue'},
         {'color': 'red', 'fill': True}, {'color': 'red', 'fill': True}),
        ('point', {'default_style': 'ds9', 'edgecolor': 'blue',
                   'facecolor': 'blue', 'marker': '+'},
         {'c': 'red', 'ms': 3},
         {'color': 'red', 'marker': '+', 'markersize': 3,
          'fillstyle': 'none'}),
        ('Line2D', {'linewidth': 2, 'color': 'blue'}, {'lw': 5, 'ls': ':'},
         {'color': 'blue', 'linewidth': 5, 'linestyle': ':'}),
        ('Line2D', {'dashes': (5, 2)}, {'ls': ':'}, {'linestyle': ':'}),
        ('Line2D', {'dashes': (5, 2)}, {'lw': 2},
         {'dashes': (5, 2), 'linewidth': 2}),
        ('Text', {'font': 'helvetica', 'fontname': 'times'},
         {'family': 'courier'}, {'fontfamily': 'courier'}),
        ('Patch', {'default_style': 'ds9'}, {'color': None},
         {'edgecolor': '#00ff00', 'facecolor': '#00ff00', 'fill': False}),
        ('point', {'color': 'blue'}, {'color': None, 'ms': 3},
         {'color': 'blue', 'marker': 'o', 'markersize': 3,
          'fillstyle': 'none'}),
        ('Patch', {'color': 'blue'}, {'edgecolor': None, 'fc': None},
         {'edgecolor': 'blue', 'facecolor': 'blue', 'fill': False}),
        ('point', {'edgecolor': 'blue'}, {'mec': None},
         {'markeredgecolor': 'blue', 'marker': 'o', 'fillstyle': 'none'}),
        ('Text', {'fontname': 'serif', 'fontsize': 10},
         {'fontproperties': 'monospace', 'size': 20},
         {'fontproperties': 'monospace', 'fontsize': 20}),
    ])
    def test_kwargs_override_visual(self, artist, visual, kwargs, expected):
        visual = RegionVisual(visual)
        input_kwargs = kwargs.copy()
        result = visual.define_mpl_kwargs(artist, overrides=kwargs)
        assert result == expected
        assert kwargs == input_kwargs

    def test_kwargs_alias_conflict(self):
        match = 'which are aliases of one another'
        with pytest.raises(TypeError, match=match):
            RegionVisual().define_mpl_kwargs('Text',
                                             overrides={'size': 1,
                                                        'fontsize': 2})

    @pytest.mark.parametrize('artist', ['Patch', 'point', 'Text', 'Line2D'])
    def test_valid_keys_are_valid_for_artist(self, artist):
        """
        Test that a region can be drawn with any valid visual key.
        """
        assert set(VISUAL_VALUES) == set(RegionVisual.valid_keys)
        for key, value in VISUAL_VALUES.items():
            region = make_region(artist, {key: value})
            assert draw_region(region) is not None

    @pytest.mark.parametrize('artist', ['Patch', 'point', 'Text', 'Line2D'])
    def test_string_values_can_be_drawn(self, artist):
        """
        Test that a region can be drawn with the string values that the
        CRTF reader stores.
        """
        visual = {'color': '2ee6d6', 'linewidth': '2', 'linestyle': '-',
                  'symsize': '3', 'symthick': '2', 'symbol': '+',
                  'font': 'DejaVu Sans', 'fontsize': '10pt',
                  'fontstyle': 'bold', 'usetex': 'false',
                  'labelcolor': 'green', 'labelpos': 'top'}
        assert draw_region(make_region(artist, visual)) is not None

    def test_point(self):
        visual = {'point': 'diamond', 'symsize': 7, 'symthick': 3,
                  'color': 'red', 'fill': True}
        artist = draw_region(make_region('point', visual))
        assert artist.get_marker() == 'D'
        assert artist.get_markersize() == 7
        assert artist.get_markeredgewidth() == 3
        assert artist.get_fillstyle() == 'full'
        assert artist.get_markeredgecolor() == 'red'
        assert artist.get_markerfacecolor() == 'red'

        artist = draw_region(make_region('point', visual), color='blue')
        assert artist.get_markeredgecolor() == 'blue'
        assert artist.get_markerfacecolor() == 'blue'

    def test_patch(self):
        visual = {'color': 'red', 'fill': True, 'default_style': 'ds9'}
        artist = draw_region(make_region('Patch', visual))
        assert artist.get_fill()
        assert artist.get_edgecolor() == (1, 0, 0, 1)
        assert artist.get_facecolor() == (1, 0, 0, 1)

        # A color keyword must not emit a matplotlib warning.
        artist = draw_region(make_region('Patch', visual), color='blue',
                             lw=3)
        assert artist.get_edgecolor() == (0, 0, 1, 1)
        assert artist.get_facecolor() == (0, 0, 1, 1)
        assert artist.get_linewidth() == 3

        artist = draw_region(make_region('Patch', {'fill': 'false'}))
        assert not artist.get_fill()

    def test_text(self):
        visual = {'fontsize': '11pt', 'fontstyle': 'bold',
                  'usetex': 'false', 'default_style': 'ds9'}
        artist = draw_region(make_region('Text', visual))
        assert artist.get_fontsize() == 11
        assert artist.get_fontstyle() == 'normal'
        assert artist.get_fontweight() == 'bold'
        assert not artist.get_usetex()
        assert artist.get_ha() == 'center'

        artist = draw_region(make_region('Text', visual), fontsize=20,
                             horizontalalignment='left', style='italic')
        assert artist.get_fontsize() == 20
        assert artist.get_fontstyle() == 'italic'
        assert artist.get_ha() == 'left'

    def test_text_fontproperties(self):
        from matplotlib.font_manager import FontProperties

        visual = {'fontname': 'serif', 'fontsize': 10, 'fontweight': 'bold'}
        fontprops = FontProperties(family='monospace', size=20)
        artist = draw_region(make_region('Text', visual),
                             fontproperties=fontprops)
        assert artist.get_fontfamily() == ['monospace']
        assert artist.get_fontsize() == 20
        assert artist.get_fontweight() == 'normal'

        artist = draw_region(make_region('Text', visual), font='monospace')
        assert artist.get_fontfamily() == ['monospace']

    @pytest.mark.parametrize('region', [
        CirclePixelRegion(PixCoord(5, 5), 2),
        EllipsePixelRegion(PixCoord(5, 5), 3, 2),
        RectanglePixelRegion(PixCoord(5, 5), 3, 2),
        PolygonPixelRegion(PixCoord([1, 3, 2], [1, 1, 4])),
        RegularPolygonPixelRegion(PixCoord(5, 5), 5, 2),
        CircleAnnulusPixelRegion(PixCoord(5, 5), 1, 2),
        EllipseAnnulusPixelRegion(PixCoord(5, 5), 1, 2, 2, 4),
        RectangleAnnulusPixelRegion(PixCoord(5, 5), 1, 2, 2, 4),
    ])
    def test_patch_region_keywords(self, region):
        region.visual = {'color': 'blue', 'linewidth': 1,
                         'default_style': 'ds9'}
        artist = draw_region(region)
        assert artist.get_edgecolor() == (0, 0, 1, 1)
        assert artist.get_linewidth() == 1
        assert not artist.get_fill()

        artist = draw_region(region, color='red', lw=3, fill=True)
        assert artist.get_edgecolor() == (1, 0, 0, 1)
        assert artist.get_facecolor() == (1, 0, 0, 1)
        assert artist.get_linewidth() == 3
        assert artist.get_fill()

        artist = draw_region(region, ec='red')
        assert artist.get_edgecolor() == (1, 0, 0, 1)

    def test_line(self):
        visual = {'dashes': (5, 2), 'color': 'blue'}
        artist = draw_region(make_region('Line2D', visual), ls=':', c='red')
        assert artist.get_linestyle() == ':'
        assert artist.get_color() == 'red'
