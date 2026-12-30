// Flat ESLint config for the static front end.
//
// Committed rather than improvised. Lint had been run from a throwaway config
// written fresh each time, which meant the rule set drifted between runs and
// nothing enforced it in CI — so a lint-clean claim meant only "clean under
// whatever rules were typed that day".
//
// The react-hooks rules earn their place here specifically: every chart in
// this app is a `useEffect` that reads resolved CSS custom properties through
// `css()` and draws into a ref. A missing dependency there does not throw, it
// silently paints with the previous theme's colours or the previous gene's
// data, which is exactly the class of bug this project cannot afford.

import js from "@eslint/js";
import globals from "globals";
import reactHooks from "eslint-plugin-react-hooks";
import react from "eslint-plugin-react";

export default [
  { ignores: ["dist/**", "node_modules/**", "playwright-report/**", "test-results/**"] },

  {
    files: ["**/*.{js,jsx,mjs}"],
    languageOptions: {
      ecmaVersion: 2023,
      sourceType: "module",
      parserOptions: { ecmaFeatures: { jsx: true } },
      globals: { ...globals.browser, ...globals.node },
    },
    plugins: { "react-hooks": reactHooks, react },
    rules: {
      ...js.configs.recommended.rules,
      ...reactHooks.configs.recommended.rules,
      "no-unused-vars": ["error", { argsIgnorePattern: "^_" }],
      // Without this, every component is "unused": the base rule does not
      // count a JSX tag as a reference to the binding it resolves to.
      "react/jsx-uses-vars": "error",
      "react/jsx-uses-react": "error",
    },
  },

  // Playwright specs run in Node and drive a browser; `page.evaluate` bodies
  // are authored against browser globals, so both sets are in scope above and
  // the hooks rules have nothing to say about them.
  {
    files: ["tests/**/*.js", "*.config.{js,mjs}", "validate_palette.js"],
    rules: { "react-hooks/rules-of-hooks": "off" },
  },
];
