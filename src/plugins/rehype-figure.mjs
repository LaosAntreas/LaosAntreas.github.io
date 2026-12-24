// ![alt](./file.png "Caption") on its own line becomes <figure> with a <figcaption>.
export function rehypeFigure() {
  const walk = (node) => {
    for (const child of node.children ?? []) {
      const kids = (child.children ?? []).filter((n) => !(n.type === 'text' && !n.value.trim()));
      const img = kids[0];
      if (child.tagName === 'p' && kids.length === 1 && img.tagName === 'img' && img.properties.title) {
        const caption = img.properties.title;
        delete img.properties.title;
        child.tagName = 'figure';
        child.children = [img, { type: 'element', tagName: 'figcaption', properties: {}, children: [{ type: 'text', value: caption }] }];
      } else walk(child);
    }
  };
  return walk;
}
