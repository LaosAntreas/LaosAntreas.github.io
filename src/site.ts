// Everything personal on the site lives here.
// The blog link is added automatically once there is a post in src/content/blog/.
interface Link { label: string; href: string; newTab?: boolean }

export const site = {
  name: 'Antreas Laos',
  role: 'MSc in Artificial Intelligence, University of Amsterdam',
  about:
    'I study machine learning where probability meets geometry, from Bayesian models of networks to deep generative models. Before Amsterdam, I studied computer science at the University of Cyprus and did research at the Cyprus Institute and the KIOS Center of Excellence.',
  links: [
    { label: 'email', href: 'mailto:andreas.laos03@gmail.com' },
    { label: 'github', href: 'https://github.com/LaosAntreas' },
    { label: 'linkedin', href: 'https://www.linkedin.com/in/antreas-laos' },
    { label: 'cv', href: '/cv.pdf', newTab: true }, // the file is public/cv.pdf
    // { label: 'scholar', href: 'https://scholar.google.com/citations?user=YOUR_ID' },
  ] as Link[],
};
