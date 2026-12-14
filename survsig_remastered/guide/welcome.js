export default function ({parentElement, data, setTriggerValue}) {
  const root = parentElement.querySelector("#welcome");
  bindCitation(root);
  const arrow = '<svg class="arrow" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M4 12h16m-7-7 7 7-7 7"/></svg>';

  function card(key) {
    const topic = data.cards[key];
    const button = document.createElement("button");
    button.className = "card " + topic.color;
    button.dataset.topic = key;
    button.innerHTML = '<span class="card-text"><b></b><span class="question"></span></span>' + icon(topic);
    const title = button.querySelector("b");
    title.textContent = topic.title;
    title.insertAdjacentHTML("beforeend", arrow);
    button.querySelector(".question").textContent = topic.question;
    return button;
  }

  root.querySelector("#analysis").replaceChildren(
    ...["single", "cluster", "ssgsea", "handling", "finder", "ontology", "statistics"].map(card)
  );
  root.querySelector("#resources").replaceChildren(card("plots"), card("methods"));
  const start = root.querySelector("#start-demo");
  start.hidden = data.demoActive;
  root.querySelector(".quick p").hidden = data.demoActive;
  root.querySelector("#demo-active").hidden = !data.demoActive;
  start.onclick = () => setTriggerValue("demo", true);
  root.onclick = event => {
    const target = event.target.closest("button[data-topic]");
    if (target) setTriggerValue("topic", target.dataset.topic);
  };
}
