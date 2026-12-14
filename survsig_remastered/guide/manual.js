// Keep search, expanded sections and illustrations local to this mounted guide.
// A fragment response delivers just the next requested public screenshot.
export default function ({parentElement, data, setTriggerValue}) {
  const root = parentElement.querySelector("#manual");
  if (root.receiveImage) {
    root.receiveImage(data.photo, setTriggerValue);
    return;
  }

  const citation = bindCitation(root);
  const {topics, frames} = data;
  const byId = id => root.querySelector("#" + id);
  const article = byId("article");
  const query = byId("query");
  const modal = byId("zoom");
  const select = byId("mobile-list");
  let chapter = data.topic;
  let request = setTriggerValue;
  let pending = null;
  const images = new Map();

  function loadVisibleImages() {
    for (const frame of root.querySelectorAll(".shot[data-image]")) {
      const key = frame.dataset.image;
      if (frame.closest("details:not([open])")) continue;
      if (!images.has(key)) {
        if (!pending) {
          pending = key;
          request("image", key);
        }
        continue;
      }
      frame.removeAttribute("data-image");
      const source = images.get(key);
      if (!source) {
        frame.textContent = "Screenshot unavailable. Follow the steps above.";
        frame.style.aspectRatio = "auto";
        continue;
      }
      const [top, bottom, left = 388, width = 828] = frame.crop;
      const img = document.createElement("img");
      img.alt = frame.dataset.alt;
      img.style.width = 100 * 1280 / width + "%";
      img.style.left = -100 * left / width + "%";
      img.style.top = -100 * top / (bottom - top) + "%";
      img.onerror = () => {
        frame.textContent = "Screenshot unavailable. Follow the steps above.";
        frame.style.aspectRatio = "auto";
      };
      img.src = source;
      frame.replaceChildren(img);
    }
  }

  root.receiveImage = (photo, trigger) => {
    request = trigger;
    if (photo) images.set(photo.name, photo.url);
    pending = null;
    loadVisibleImages();
  };
  root.receiveImage(data.photo, request);

  function screenshot(section) {
    const frame = document.createElement("span");
    frame.crop = section.crop || frames[section.image];
    const [top, bottom, , width = 828] = frame.crop;
    frame.className = "shot";
    frame.style.aspectRatio = width + " / " + (bottom - top);
    frame.dataset.image = section.image;
    frame.dataset.alt = section.caption.replaceAll("**", "");
    frame.textContent = "Loading screenshot…";
    return frame;
  }

  function enlarge(section) {
    const [top, bottom, , width = 828] = section.crop || frames[section.image];
    modal.classList.toggle("sidebar", width <= 400);
    modal.classList.toggle("single-plot", width > 400 && width <= 600);
    modal.style.setProperty("--shot-ratio", String(width / (bottom - top)));
    byId("modal-heading").textContent = section.title;
    byId("big").replaceChildren(screenshot(section));
    byId("caption").innerHTML = rich(section.caption);
    modal.showModal();
    byId("big").scrollTo(0, 0);
    loadVisibleImages();
  }

  byId("close").onclick = () => modal.close();
  modal.onclick = event => {
    const bounds = modal.getBoundingClientRect();
    if (event.target === modal && (event.clientX < bounds.left || event.clientX > bounds.right ||
        event.clientY < bounds.top || event.clientY > bounds.bottom)) modal.close();
  };
  modal.onclose = () => byId("big").replaceChildren();

  function illustration(section) {
    const figure = document.createElement("figure");
    figure.innerHTML = '<button class="frame"></button><figcaption><span></span>'
      + '<button class="enlarge">Enlarge ↗</button></figcaption>';
    const frame = figure.querySelector(".frame");
    frame.setAttribute("aria-label", "Enlarge screenshot of " + section.title);
    frame.append(screenshot(section));
    figure.querySelector("figcaption span").innerHTML = rich(section.caption);
    figure.querySelectorAll("button").forEach(button => button.onclick = () => enlarge(section));
    return figure;
  }

  // The only formatting in the local, English guide is **bold**.
  function rich(text) {
    const escaped = document.createElement("span");
    escaped.textContent = text;
    return escaped.innerHTML.replace(/\*\*(.+?)\*\*/g, "<strong>$1</strong>");
  }

  function references() {
    const list = document.createElement("div");
    list.className = "cohort-references";
    for (const study of data.studies) {
      const row = document.createElement("div");
      const name = document.createElement("strong");
      const summary = document.createElement("p");
      const link = document.createElement("a");
      name.textContent = study.name;
      summary.textContent = study.description;
      link.href = study.url;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      link.textContent = study.citation + " ↗";
      row.append(name, summary, link);
      list.append(row);
    }
    return list;
  }

  function panel(key, section, searching, opened) {
    const details = document.createElement("details");
    const label = searching ? "<small>" + rich(topics[key].title) + "</small>" : "";
    details.innerHTML = "<summary><span>" + label + rich(section.title) + "</span></summary>";
    function showContent() {
      if (!details.open || !details.isConnected) return;
      if (details.children.length === 1) {
        const block = document.createElement("div");
        block.className = frames[section.image][3] <= 400 ? "content side" : "content";
        const steps = section.steps.map(step => "<li><span>" + rich(step) + "</span></li>");
        block.innerHTML = "<div><ol>" + steps.join("") + "</ol>"
          + '<p class="note">' + rich(section.note) + "</p></div>";
        if (section.example) {
          const code = document.createElement("pre");
          code.className = "example";
          code.textContent = section.example;
          block.querySelector("ol").after(code);
        }
        if (section.comparison) {
          const pair = document.createElement("div");
          pair.className = "comparison";
          pair.append(illustration(section), illustration({title: section.title, ...section.comparison}));
          block.append(pair);
        } else {
          block.append(illustration(section));
        }
        details.append(block);
        if (section.references) details.append(references());
      }
      loadVisibleImages();
    }
    details.ontoggle = showContent;
    article.append(details);
    details.open = opened;
    if (opened) showContent();
  }

  // Whole words for abbreviations keep NES distinct from genes, and GO from grouping.
  const normalize = text => text.toLowerCase().replaceAll("ε²", " epsilon squared ")
    .replace(/[.,]/g, "").replace(/[^a-z0-9]+/g, " ").trim();
  const exact = new Set("nes gsea go hr ph lr km os bp mf cc or and x y k f p z bh u id ann ica all csv zip fa xls".split(" "));
  const index = Object.entries(topics).flatMap(([key, topic]) => topic.sections.map(section => ({
    key, section,
    title: " " + normalize(section.title) + " ",
    keywords: " " + normalize(section.keywords || "") + " ",
    words: normalize([topic.title, section.keywords, section.title, ...section.steps,
      section.note, section.caption, section.example,
      section.image === "citation" ? citation : "",
      section.references ? data.studies.flatMap(study => Object.values(study)).join(" ") : ""
    ].join(" ")).split(" ")
  })));

  function showArticle() {
    const value = normalize(query.value);
    const terms = value.split(" ");
    const hits = index.filter(entry => value
      ? terms.every(term => entry.words.some(word => exact.has(term) ? term === word : word.startsWith(term)))
      : entry.key === chapter);
    if (value && hits.length > 1) {
      // Prefer the guide devoted to a control over incidental mentions. Keep chapter order for ties.
      const phrase = " " + value + " ";
      const rank = entry => entry.title.includes(phrase) ? 0 : entry.keywords.includes(phrase) ? 1 : 2;
      hits.sort((a, b) => rank(a) - rank(b));
    }
    byId("chapters").querySelectorAll("button").forEach(button =>
      button.setAttribute("aria-current", String(!value && chapter === button.dataset.topic)));
    byId("clear").hidden = !query.value;
    select.value = value ? "" : chapter;
    article.innerHTML = '<h2 tabindex="-1" aria-live="polite"></h2><p></p>';
    const heading = article.querySelector("h2");
    const intro = article.querySelector("p");
    if (value) {
      heading.textContent = hits.length === 0 ? "No matching guides" :
        hits.length + (hits.length === 1 ? " result" : " results");
      intro.textContent = hits.length ? "Open a section to see the steps and screenshot." :
        "Try a shorter term such as NES, KM or GO.";
      const reset = document.createElement("button");
      reset.className = "reset";
      reset.textContent = "Clear search";
      reset.onclick = clearSearch;
      intro.append(" ", reset);
    } else {
      heading.textContent = topics[chapter].title;
      intro.textContent = topics[chapter].summary;
    }
    hits.forEach(({key, section}, i) => panel(key, section, !!value, i === 0 && (!value || hits.length === 1)));
  }

  function clearSearch() {
    query.value = "";
    showArticle();
    query.focus();
  }

  function openChapter(key) {
    chapter = key;
    query.value = "";
    showArticle();
    article.querySelector("h2").focus({preventScroll: true});
    if (root.getBoundingClientRect().top < 0) root.scrollIntoView({block: "start"});
  }

  for (const [key, topic] of Object.entries(topics)) {
    const button = document.createElement("button");
    button.className = topic.color;
    button.dataset.topic = key;
    button.innerHTML = icon(topic) + rich(topic.title);
    button.onclick = () => openChapter(key);
    byId("chapters").append(button);
    select.add(new Option(topic.title, key));
  }
  query.oninput = showArticle;
  byId("clear").onclick = clearSearch;
  select.onchange = event => openChapter(event.target.value);
  openChapter(chapter);
}
