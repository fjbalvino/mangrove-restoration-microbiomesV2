"""Compose publication figures from the original sampling map and field photographs."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image


def save(fig, out, name):
    fig.savefig(out / (name + '.png'), dpi=600, bbox_inches='tight',
                facecolor='white', metadata={'Software': None})
    fig.savefig(out / (name + '.pdf'), bbox_inches='tight', facecolor='white',
                metadata={'Creator': None, 'Producer': None, 'CreationDate': None})
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True,
                   help='Original field_context map and photograph directory')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9,
                         'pdf.fonttype': 42})
    map_image = Image.open(a.input / 'sampling_map.png')
    fig, ax = plt.subplots(figsize=(7.1, 7.1 * map_image.height / map_image.width))
    ax.imshow(map_image); ax.axis('off'); fig.subplots_adjust(0, 0, 1, 1)
    save(fig, a.out, 'Figure_S1_sampling_map')
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 4.8))
    for letter, ax in zip('ABC', axes):
        source = Image.open(a.input / f'sampling_{letter}.jpg')
        # Rectangular crop excludes the phone interface; scientific content is
        # neither retouched nor synthesized. Keep the same crop for all panels.
        photograph = source.crop((0, round(.18 * source.height),
                                  source.width, round(.91 * source.height)))
        ax.imshow(photograph)
        ax.set_title(letter, loc='left', fontweight='bold'); ax.axis('off')
    fig.subplots_adjust(left=.01, right=.99, top=.94, bottom=.01, wspace=.04)
    save(fig, a.out, 'Figure_S2_field_sampling')
    for number, locality in [(3, 'Carmen'), (4, 'Cozumel'), (5, 'Tuxpan')]:
        fig, axes = plt.subplots(3, 2, figsize=(7.1, 8.3))
        for i, (letter, ax) in enumerate(zip('ABCDEF', axes.flat)):
            ax.imshow(Image.open(a.input / f'{locality}_{letter}.jpg'))
            stage = ['Degraded', 'Under restoration', 'Conserved'][i // 2]
            ax.set_title(f'{letter}  {stage}', loc='left', fontweight='bold')
            ax.axis('off')
        fig.subplots_adjust(left=.01, right=.99, bottom=.01, top=.97,
                            hspace=.13, wspace=.04)
        save(fig, a.out, f'Figure_S{number}_{locality}_field_settings')


if __name__ == '__main__':
    main()
