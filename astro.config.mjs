import { defineConfig } from 'astro/config';
import { unified } from '@astrojs/markdown-remark';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';
import { rehypeFigure } from './src/plugins/rehype-figure.mjs';

export default defineConfig({
  site: 'https://laosantreas.github.io',
  devToolbar: { enabled: false },
  markdown: {
    shikiConfig: { theme: 'min-dark' },
    processor: unified({ remarkPlugins: [remarkMath], rehypePlugins: [rehypeKatex, rehypeFigure] }),
  },
});
