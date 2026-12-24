import { getCollection } from 'astro:content';

// Drafts show up in `npm run dev` but are left out of the built site.
export async function getPosts() {
  const posts = await getCollection('blog', ({ data }) => import.meta.env.DEV || !data.draft);
  return posts.sort((a, b) => +b.data.date - +a.data.date);
}
export const isoDate = (d: Date) => d.toISOString().slice(0, 10);
